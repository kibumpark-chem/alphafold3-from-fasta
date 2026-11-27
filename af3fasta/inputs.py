"""Read FASTA (or AF3 JSON) inputs and turn them into AF3 prediction jobs.

FASTA rules (full description: docs/INPUT_FORMAT.md)
  * One FASTA file = one prediction; every record in it is a chain of the same model.
    (--split: every record is its own prediction instead.)
  * The header may start with a type:   >TYPE|name   TYPE = protein (default), dna,
    dsdna (adds the reverse-complement strand), rna, ligand (CCD code or SMILES),
    ccd, smiles, ion.
  * copies=N anywhere in the header adds N identical copies (homo-oligomers, 2x ATP ...).
  * ':' inside a polymer sequence separates chains (ColabFold style).
  * UniProt headers (>sp|P61221|ABCE1_HUMAN ...) are read as proteins named ABCE1_HUMAN.

AF3 JSON files (dialect "alphafold3") are accepted as they are; protein/RNA
chains without an MSA get one from the pipeline's MSA step.
"""
import copy
import gzip
import json
import os
import re

from af3fasta.common import RESERVED_NAMES, bucket_for, cache_key, chain_id, input_hash, sanitise_name

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CCD_TABLE = os.path.join(REPO, 'data', 'ccd_heavy_atoms.tsv.gz')

TYPE_WORDS = {
    'protein': 'protein', 'prot': 'protein', 'peptide': 'protein',
    'dna': 'dna', 'ssdna': 'dna', 'dsdna': 'dsdna',
    'rna': 'rna',
    'ligand': 'ligand', 'ccd': 'ccd', 'ion': 'ccd', 'smiles': 'smiles',
}
FASTA_SUFFIXES = ('.fasta', '.fa', '.faa', '.fas', '.fna', '.txt', '.seq')
STANDARD_AA = set('ACDEFGHIKLMNPQRSTVWY')
DNA_LETTERS = set('ACGTN')
RNA_LETTERS = set('ACGUN')
COMPLEMENT = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
# Token cost assumed for a ligand whose size we cannot look up (userCCD entries).
UNKNOWN_LIGAND_TOKENS = 50


class InputError(Exception):
    """A problem with the user's input. The message is shown as-is."""


# --------------------------------------------------------------------------- CCD
_CCD = None


def ccd_table():
    """{code: (heavy_atoms, name)} from data/ccd_heavy_atoms.tsv.gz."""
    global _CCD
    if _CCD is None:
        _CCD = {}
        with gzip.open(CCD_TABLE, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                code, heavy, name = line.rstrip('\n').split('\t')
                _CCD[code] = (int(heavy), name)
    return _CCD


def smiles_heavy_atoms(smiles):
    """Count heavy atoms in a SMILES string (approximate; refined by RDKit later)."""
    n = 0
    for m in re.finditer(r'\[([^\]]+)\]|Br|Cl|[BCNOPSFI]|[bcnops]', smiles):
        inside = m.group(1)
        if inside is None:
            n += 1
            continue
        el = re.match(r'\d*([A-Z][a-z]?|[a-z]{1,2})', inside)
        if el and el.group(1) not in ('H', 'D', 'T'):
            n += 1
    return n


# --------------------------------------------------------------------------- data classes
class Chain(object):
    """One entity of a prediction: a polymer chain or a ligand, possibly with copies."""

    def __init__(self, kind, label, copies=1, sequence=None, ccd=None, smiles=None,
                 tokens_per_copy=None, msa_key=None, note=''):
        self.kind = kind            # protein | dna | rna | ligand
        self.label = label
        self.copies = copies
        self.sequence = sequence
        self.ccd = ccd
        self.smiles = smiles
        self.tokens_per_copy = tokens_per_copy
        self.msa_key = msa_key      # set for protein/rna chains that need an MSA search
        self.note = note
        self.ids = []

    @property
    def tokens(self):
        return self.tokens_per_copy * self.copies

    def describe(self, with_copies=True):
        if self.kind == 'ligand':
            what = 'ligand {} ({})'.format(self.ccd, self.note) if self.ccd else \
                'ligand SMILES {} ({} heavy atoms)'.format(_short(self.smiles, 28), self.tokens_per_copy)
        else:
            unit = 'aa' if self.kind == 'protein' else 'nt'
            what = '{} {} ({} {})'.format(self.kind, self.label, len(self.sequence), unit)
        return what + (' x{}'.format(self.copies) if self.copies > 1 and with_copies else '')


def _short(text, n):
    return text if len(text) <= n else text[:n - 3] + '...'


class Prediction(object):
    def __init__(self, name, source, chains, skeleton, from_json=False, warnings=None):
        self.name = name
        self.source = source
        self.chains = chains
        self.skeleton = skeleton
        self.from_json = from_json
        self.warnings = warnings or []
        self.samples = None
        # set by the planner
        self.tier = None
        self.estimate = None

    @property
    def tokens(self):
        return sum(c.tokens for c in self.chains)

    @property
    def bucket(self):
        return bucket_for(self.tokens)

    @property
    def seeds(self):
        return len(self.skeleton['modelSeeds'])

    @property
    def msa_keys(self):
        return sorted({c.msa_key for c in self.chains if c.msa_key})

    def hash(self):
        return input_hash(self.skeleton, self.samples)


# --------------------------------------------------------------------------- FASTA
def read_fasta_records(path):
    """[(header, [sequence lines], line_number)] from a FASTA file."""
    records = []
    with open(path) as f:
        text = f.read()
    if text.startswith('﻿'):
        text = text[1:]
    for lineno, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith(';') or line.startswith('#'):
            continue
        if line.startswith('>'):
            records.append([line[1:].strip(), [], lineno])
        elif not records:
            raise InputError('{}: line {}: sequence before the first ">" header.\n'
                             '  A FASTA file looks like:\n    >my_protein\n    MKTAYIAKQR...'
                             .format(path, lineno))
        else:
            records[-1][1].append(line)
    if not records:
        raise InputError('{}: no FASTA records found (a record starts with ">")'.format(path))
    return records


def parse_header(header):
    """'>dna|promoter copies=2 blah' -> (type or None, label, copies, warnings)."""
    warnings = []
    copies = 1
    m = re.search(r'(?:^|\s)copies\s*=\s*(\S+)', header, re.I)
    if m:
        try:
            copies = int(m.group(1))
        except ValueError:
            raise InputError('header ">{}": copies must be a whole number'.format(header))
        if not 1 <= copies <= 200:
            raise InputError('header ">{}": copies must be between 1 and 200'.format(header))
        header = (header[:m.start()] + ' ' + header[m.end():]).strip()
    words = header.split()
    first = words[0] if words else ''
    kind = None
    if '|' in first:
        prefix, rest = first.split('|', 1)
        kind = TYPE_WORDS.get(prefix.lower())
        if kind:
            label = rest.split('|')[0] or (words[1] if len(words) > 1 else prefix.lower())
        else:
            parts = first.split('|')
            # UniProt: sp|P61221|ABCE1_HUMAN -> ABCE1_HUMAN
            label = parts[2] if parts[0] in ('sp', 'tr') and len(parts) >= 3 and parts[2] else first
    else:
        label = first or 'chain'
        if first.lower() in TYPE_WORDS and first.lower() not in ('protein', 'prot', 'peptide'):
            warnings.append('header ">{}" starts with "{}" but has no "|"; it is read as a PROTEIN. '
                            'For a {} write ">{}|name".'.format(header, first, first.lower(), first.lower()))
    return kind, label, copies, warnings


def _clean_polymer(seq_lines, kind, where):
    seq = ''.join(seq_lines)
    seq = re.sub(r'[\s\d]', '', seq).upper()
    if seq.endswith('*'):
        seq = seq[:-1]
    bad = sorted(set(re.sub(r'[A-Z:]', '', seq)))
    if bad:
        hint = ''
        if '-' in bad or '.' in bad:
            hint = ' (looks like an alignment: remove the gap characters)'
        elif set(bad) & set('()[]=#@+'):
            hint = ' (looks like a SMILES string: use a header like ">smiles|name")'
        raise InputError('{}: unexpected character(s) {} in the {} sequence{}'.format(
            where, ' '.join(repr(b) for b in bad), kind, hint))
    return seq


def record_to_chains(header, seq_lines, where, warnings):
    """One FASTA record -> list of Chain (several when ':' separates chains or for dsDNA)."""
    kind, label, copies, w = parse_header(header)
    warnings.extend('{}: {}'.format(where, x) for x in w)
    kind = kind or 'protein'
    label = sanitise_name(label)[:40]

    if kind in ('ligand', 'ccd', 'smiles'):
        text = ''.join(''.join(seq_lines).split())
        if not text:
            text = label  # ">ion|MG" or ">ligand|ATP" with no sequence line
        return [_ligand_chain(kind, text, label, copies, where, warnings)]

    seq = _clean_polymer(seq_lines, 'DNA' if kind == 'dsdna' else kind, where)
    parts = [p for p in seq.split(':')]
    if any(not p for p in parts):
        raise InputError('{}: empty sequence'.format(where))
    chains = []
    for i, part in enumerate(parts):
        lab = label if len(parts) == 1 else '{}_{}'.format(label, i + 1)
        chains.extend(_polymer_chains(kind, part, lab, copies, where, warnings))
    return chains


def _polymer_chains(kind, seq, label, copies, where, warnings):
    if kind == 'protein':
        odd = sorted(set(seq) - STANDARD_AA)
        if odd:
            warnings.append('{}: non-standard letter(s) {} in protein {}; AF3 models them as unknown '
                            'residues.'.format(where, ','.join(odd), label))
        if len(seq) >= 10 and set(seq) <= (DNA_LETTERS | {'U'}):
            warnings.append('{}: protein {} contains only A/C/G/T/U/N - if it is DNA or RNA, start the '
                            'header with ">dna|" or ">rna|".'.format(where, label))
        if len(seq) < 10:
            warnings.append('{}: protein {} is only {} residues long. If it is a ligand, write '
                            '">ligand|{}".'.format(where, label, len(seq), label))
        return [Chain('protein', label, copies, sequence=seq, tokens_per_copy=len(seq),
                      msa_key=cache_key('protein', seq))]
    if kind == 'rna':
        if not set(seq) <= RNA_LETTERS:
            hint = ' (RNA uses U, not T: is this DNA?)' if 'T' in seq else ''
            raise InputError('{}: RNA {} may only contain A, C, G, U, N{}'.format(where, label, hint))
        return [Chain('rna', label, copies, sequence=seq, tokens_per_copy=len(seq),
                      msa_key=cache_key('rna', seq))]
    # dna / dsdna
    if not set(seq) <= DNA_LETTERS:
        hint = ' (DNA uses T, not U: is this RNA?)' if 'U' in seq else ''
        raise InputError('{}: DNA {} may only contain A, C, G, T, N{}'.format(where, label, hint))
    chains = [Chain('dna', label, copies, sequence=seq, tokens_per_copy=len(seq))]
    if kind == 'dsdna':
        rc = ''.join(COMPLEMENT[b] for b in reversed(seq))
        chains.append(Chain('dna', label + '_rc', copies, sequence=rc, tokens_per_copy=len(rc),
                            note='reverse complement of ' + label))
    return chains


def _ligand_chain(kind, text, label, copies, where, warnings):
    table = ccd_table()
    looks_like_code = re.match(r'^[A-Za-z0-9]{1,5}$', text) is not None
    if kind == 'ccd' or (kind == 'ligand' and looks_like_code and text.upper() in table):
        code = text.upper()
        if code not in table:
            raise InputError('{}: "{}" is not a known CCD ligand code. Look it up at '
                             'https://www.ebi.ac.uk/pdbe-srv/pdbechem/ or give a SMILES string '
                             'with ">smiles|name".'.format(where, text))
        heavy, name = table[code]
        if heavy == 0:
            raise InputError('{}: CCD code {} has no atoms and cannot be modelled'.format(where, code))
        if kind == 'ligand' and re.match(r'^[BCNOPSFIcnops]+$', text):
            warnings.append('{}: "{}" was read as the CCD code {} ({}). If you meant a SMILES '
                            'string, use ">smiles|{}".'.format(where, text, code, name, label))
        return Chain('ligand', label, copies, ccd=code, tokens_per_copy=heavy, note=name)
    if kind == 'ligand' and looks_like_code and text.upper() == text:
        raise InputError('{}: "{}" is not a known CCD code. Check the spelling (e.g. ATP, ADP, HEM, '
                         'MG, ZN); if it is a SMILES string, use ">smiles|{}".'.format(where, text, label))
    heavy = smiles_heavy_atoms(text)
    if heavy == 0:
        raise InputError('{}: could not read "{}" as a SMILES string'.format(where, text))
    return Chain('ligand', label, copies, smiles=text, tokens_per_copy=heavy)


# --------------------------------------------------------------------------- skeleton JSON
def build_skeleton(name, chains, seeds, json_version):
    """AF3 input JSON without MSAs/templates (those are filled in on the GPU node)."""
    sequences = []
    n = 0
    for c in chains:
        c.ids = [chain_id(n + i) for i in range(c.copies)]
        n += c.copies
        cid = c.ids[0] if c.copies == 1 else c.ids
        if c.kind == 'ligand':
            body = {'id': cid}
            if c.ccd:
                body['ccdCodes'] = [c.ccd]
            else:
                body['smiles'] = c.smiles
        else:
            body = {'id': cid, 'sequence': c.sequence}
        if json_version >= 4:
            body['description'] = c.label
        sequences.append({c.kind: body})
    return {'name': name, 'modelSeeds': list(range(1, seeds + 1)), 'sequences': sequences,
            'dialect': 'alphafold3', 'version': json_version}


# --------------------------------------------------------------------------- JSON passthrough
def read_af3_json(path, warnings):
    try:
        with open(path) as f:
            job = json.load(f)
    except ValueError as e:
        raise InputError('{}: not valid JSON ({})'.format(path, e))
    if not isinstance(job, dict) or job.get('dialect') != 'alphafold3':
        raise InputError('{}: only AlphaFold 3 input JSON ("dialect": "alphafold3") is supported. '
                         'For AlphaFold Server JSON, write the sequences as FASTA instead.'.format(path))
    job = copy.deepcopy(job)
    base = os.path.dirname(os.path.realpath(path))
    dirs = {base}

    def resolve(p):
        # real path (no symlinks, so the container can see it) and bind its folder
        full = os.path.realpath(os.path.join(base, os.path.expanduser(p)))
        dirs.add(os.path.dirname(full))
        return full

    chains = []
    for entry in job.get('sequences', []):
        (kind, body), = entry.items()
        ids = body['id'] if isinstance(body['id'], list) else [body['id']]
        label = body.get('description') or ids[0]
        for key in ('unpairedMsaPath', 'pairedMsaPath'):
            if body.get(key):
                body[key] = resolve(body[key])
        for t in body.get('templates') or []:
            if t.get('mmcifPath'):
                t['mmcifPath'] = resolve(t['mmcifPath'])
        if kind in ('protein', 'rna', 'dna'):
            seq = body['sequence']
            has_msa = 'unpairedMsa' in body or 'unpairedMsaPath' in body
            key = cache_key(kind, seq) if kind in ('protein', 'rna') and not has_msa else None
            c = Chain(kind, label, len(ids), sequence=seq, tokens_per_copy=len(seq), msa_key=key)
        elif kind == 'ligand':
            if 'smiles' in body:
                c = Chain('ligand', label, len(ids), smiles=body['smiles'],
                          tokens_per_copy=smiles_heavy_atoms(body['smiles']))
            else:
                table = ccd_table()
                tokens = 0
                for code in body['ccdCodes']:
                    if code in table:
                        tokens += table[code][0]
                    else:
                        tokens += UNKNOWN_LIGAND_TOKENS
                        warnings.append('{}: ligand {} is not in the standard CCD (userCCD?); assuming '
                                        '{} tokens'.format(path, code, UNKNOWN_LIGAND_TOKENS))
                c = Chain('ligand', label, len(ids), ccd='+'.join(body['ccdCodes']),
                          tokens_per_copy=tokens, note='from JSON')
        else:
            raise InputError('{}: unknown entry type "{}"'.format(path, kind))
        c.ids = ids
        chains.append(c)
    if not chains:
        raise InputError('{}: no sequences'.format(path))
    if not job.get('modelSeeds'):
        job['modelSeeds'] = [1]
    return job, chains, dirs


# --------------------------------------------------------------------------- entry point
def collect_files(paths):
    """Expand folders into the FASTA/JSON files they contain."""
    files = []
    for p in paths:
        if os.path.isdir(p):
            found = sorted(os.path.join(p, f) for f in os.listdir(p)
                           if f.lower().endswith(FASTA_SUFFIXES + ('.json',)) and not f.startswith('.'))
            if not found:
                raise InputError('folder {} contains no .fasta/.fa/.json files'.format(p))
            files.extend(found)
        elif os.path.isfile(p):
            files.append(p)
        else:
            raise InputError('file not found: {}'.format(p))
    return files


def load_predictions(paths, seeds, samples, json_version, split=False):
    """Files -> (list of Prediction, list of warnings, set of extra bind dirs)."""
    predictions, warnings, binds = [], [], set()
    for path in collect_files(paths):
        stem = sanitise_name(os.path.splitext(os.path.basename(path))[0])
        if path.lower().endswith('.json'):
            skeleton, chains, dirs = read_af3_json(path, warnings)
            binds |= dirs
            name = sanitise_name(skeleton.get('name') or stem)
            skeleton['name'] = name
            predictions.append(Prediction(name, path, chains, skeleton, from_json=True))
            continue
        records = read_fasta_records(path)
        groups = [[r] for r in records] if split else [records]
        for group in groups:
            chains = []
            for header, seq_lines, lineno in group:
                chains.extend(record_to_chains(header, seq_lines, '{}:{}'.format(path, lineno), warnings))
            if split:
                _, label, _, _ = parse_header(group[0][0])
                name = sanitise_name(label)
            else:
                name = stem
            skeleton = build_skeleton(name, chains, seeds, json_version)
            predictions.append(Prediction(name, path, chains, skeleton))

    # unique, filesystem-safe names
    seen = {}
    for p in predictions:
        base = p.name if p.name.lower() not in RESERVED_NAMES else p.name + '_pred'
        name, k = base, 1
        while name.lower() in seen:
            k += 1
            name = '{}_{}'.format(base, k)
        if name != p.name:
            warnings.append('prediction from {} renamed to "{}" (name already used)'.format(p.source, name))
        seen[name.lower()] = p
        p.name = name
        p.skeleton['name'] = name
        p.samples = samples
    return predictions, warnings, binds

