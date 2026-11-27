"""Unit tests for input parsing and GPU planning (no Slurm or GPU needed).

    cd alphafold3-from-fasta && python3 -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from af3fasta.common import bucket_for, cache_key, chain_id, parse_duration, slurm_time  # noqa: E402
from af3fasta.config import Config  # noqa: E402
from af3fasta.inputs import InputError, load_predictions, parse_header, smiles_heavy_atoms  # noqa: E402
from af3fasta.plan import assign_tiers, estimate_seconds  # noqa: E402

UBQ = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'


def fasta(text, name='test.fasta'):
    d = tempfile.mkdtemp()
    path = os.path.join(d, name)
    with open(path, 'w') as f:
        f.write(text)
    return path


def load(text, split=False, name='test.fasta'):
    preds, warnings, _ = load_predictions([fasta(text, name)], seeds=1, samples=5, json_version=4, split=split)
    return preds, warnings


class TestCommon(unittest.TestCase):
    def test_chain_ids_follow_af3(self):
        self.assertEqual([chain_id(i) for i in (0, 25, 26, 27, 51, 52)], ['A', 'Z', 'AA', 'BA', 'ZA', 'AB'])

    def test_buckets(self):
        self.assertEqual(bucket_for(76), 256)
        self.assertEqual(bucket_for(1024), 1024)
        self.assertEqual(bucket_for(1025), 1280)
        self.assertEqual(bucket_for(6000), 6000)

    def test_durations(self):
        self.assertEqual(parse_duration('3-00:00:00'), 3 * 86400)
        self.assertEqual(parse_duration('12:00:00'), 12 * 3600)
        self.assertEqual(slurm_time(3600), '01:00:00')
        self.assertEqual(slurm_time(90000), '1-01:00:00')

    def test_cache_key_depends_on_type_and_sequence(self):
        self.assertNotEqual(cache_key('protein', 'ACG'), cache_key('rna', 'ACG'))
        self.assertEqual(cache_key('protein', UBQ), cache_key('protein', UBQ))


class TestFasta(unittest.TestCase):
    def test_one_file_one_prediction(self):
        preds, _ = load('>a\n{0}\n>b\n{0}\n'.format(UBQ), name='My Complex.fasta')
        self.assertEqual(len(preds), 1)
        p = preds[0]
        self.assertEqual(p.name, 'My_Complex')
        self.assertEqual([c.ids for c in p.chains], [['A'], ['B']])
        self.assertEqual(p.tokens, 152)

    def test_split(self):
        preds, _ = load('>ubq\n{0}\n>pair\n{0}:{0}\n'.format(UBQ), split=True)
        self.assertEqual([p.name for p in preds], ['ubq', 'pair'])
        self.assertEqual(len(preds[1].chains), 2)

    def test_uniprot_header(self):
        kind, label, copies, _ = parse_header('sp|P61221|ABCE1_HUMAN ATP-binding cassette OS=Homo sapiens')
        self.assertEqual((kind, label, copies), (None, 'ABCE1_HUMAN', 1))

    def test_copies_and_types(self):
        text = ('>prot copies=2\n{}\n>dsdna|site\nAGCGTGG\n>rna|guide\nAUGCU\n'
                '>ligand|ATP copies=2\n>ion|MG\n>smiles|aspirin\nCC(=O)Oc1ccccc1C(=O)O\n').format(UBQ)
        p = load(text)[0][0]
        kinds = [(c.kind, c.copies) for c in p.chains]
        self.assertEqual(kinds, [('protein', 2), ('dna', 1), ('dna', 1), ('rna', 1), ('ligand', 2),
                                 ('ligand', 1), ('ligand', 1)])
        self.assertEqual(p.chains[2].sequence, 'CCACGCT')            # reverse complement
        self.assertEqual(p.chains[4].tokens_per_copy, 31)           # ATP heavy atoms
        self.assertEqual(p.chains[6].tokens_per_copy, 13)           # aspirin heavy atoms
        self.assertEqual(p.tokens, 2 * 76 + 7 + 7 + 5 + 62 + 1 + 13)
        ids = [c.ids for c in p.chains]
        self.assertEqual(ids[0], ['A', 'B'])
        self.assertEqual(ids[-1], ['I'])
        entry = p.skeleton['sequences'][0]['protein']
        self.assertEqual(entry['id'], ['A', 'B'])
        self.assertEqual(p.msa_keys, sorted({cache_key('protein', UBQ), cache_key('rna', 'AUGCU')}))

    def test_cleaning(self):
        p = load('>x\n1 mqifvktltg 11\nKTITLEVEPS*\n')[0][0]
        self.assertEqual(p.chains[0].sequence, 'MQIFVKTLTGKTITLEVEPS')

    def test_errors(self):
        with self.assertRaises(InputError):
            load('>x\nMKT-LLV\n')                      # alignment gap
        with self.assertRaises(InputError):
            load('>rna|r\nACGT\n')                     # T in RNA
        with self.assertRaises(InputError):
            load('>ccd|x\nNOTACODE\n')                 # unknown CCD code
        with self.assertRaises(InputError):
            load('MKTAYIAK\n')                         # no header
        with self.assertRaises(InputError):
            load('>x\nCC(=O)O\n')                      # SMILES in a protein record

    def test_ambiguous_ligand_warns(self):
        _, warnings = load('>p\n{}\n>ligand|ethanol\nCCO\n'.format(UBQ))
        self.assertTrue(any('CCD code CCO' in w for w in warnings))

    def test_bare_type_word_warns(self):
        _, warnings = load('>ligand ATP\nATP\n')
        self.assertTrue(any('no "|"' in w for w in warnings))

    def test_smiles_heavy_atoms(self):
        self.assertEqual(smiles_heavy_atoms('[2H]C([2H])([2H])Cl'), 2)
        self.assertEqual(smiles_heavy_atoms('c1ccccc1Br'), 7)


class TestPlanning(unittest.TestCase):
    def setUp(self):
        self.cfg = Config()

    def preds(self, lengths):
        text = ''.join('>p{}\n{}\n'.format(i, 'A' * n) for i, n in enumerate(lengths))
        return load(text, split=True)[0]

    def test_small_goes_to_mig_and_packs_into_two_slots(self):
        preds = self.preds([100, 200, 300, 400, 500])
        jobs, problems = assign_tiers(preds, self.cfg.tiers, {})
        self.assertFalse(problems)
        self.assertEqual({j.tier.name for j in jobs}, {'mig'})
        self.assertEqual(len(jobs), 2)
        self.assertEqual(sum(len(j.predictions) for j in jobs), 5)

    def test_full_mig_spills_over(self):
        preds = self.preds([300])
        jobs, _ = assign_tiers(preds, self.cfg.tiers, {'mig': 2})
        self.assertEqual(jobs[0].tier.name, 'full')

    def test_large_inputs(self):
        preds = self.preds([3000, 7000])
        jobs, problems = assign_tiers(preds, self.cfg.tiers, {})
        self.assertFalse(problems)
        tiers = {j.predictions[0].name: j.tier.name for j in jobs}
        self.assertEqual(tiers, {'p0': 'full', 'p1': 'h200_xl'})

    def test_estimates_grow_with_size(self):
        small, big = self.preds([500, 2000])
        tier = self.cfg.tier('full')
        self.assertLess(estimate_seconds(small, tier), estimate_seconds(big, tier))


class TestUserSettings(unittest.TestCase):
    """~/.af3fasta/settings.ini from `af3 setup`: results folder and weights location."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self._env = {k: os.environ.get(k) for k in ('AF3_SETTINGS', 'AF3_WEIGHTS')}
        os.environ['AF3_SETTINGS'] = os.path.join(self.tmp, 'settings.ini')
        os.environ.pop('AF3_WEIGHTS', None)

    def tearDown(self):
        for k, v in self._env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    def test_no_settings_keeps_current_folder(self):
        cfg = Config()
        self.assertIsNone(cfg.results_base)
        self.assertEqual(cfg.results_path(), os.path.abspath('af3_results'))
        self.assertEqual(cfg.weights, cfg.site_weights)

    def test_default_dir_replaces_home(self):
        from af3fasta.config import write_settings
        lab = os.path.join(self.tmp, 'lab')
        write_settings(default_dir=lab)
        cfg = Config()
        self.assertEqual(cfg.results_path(), os.path.join(lab, 'af3_results'))
        if not os.path.isfile(os.path.join(cfg.site_weights, 'af3.bin')):  # no copy in the old place
            self.assertEqual(cfg.weights, os.path.join(lab, 'af3_weights'))

    def test_default_dir_and_weights_are_remembered(self):
        from af3fasta.config import write_settings, read_settings
        lab = os.path.join(self.tmp, 'lab')
        write_settings(default_dir=lab, weights='/w')
        cfg = Config()
        self.assertEqual(cfg.results_path(), os.path.join(lab, 'af3_results'))
        self.assertEqual(cfg.results_path('cct_project'), os.path.join(lab, 'cct_project'))
        self.assertEqual(cfg.results_path('/abs/out'), '/abs/out')
        self.assertEqual(cfg.results_path('./here'), os.path.abspath('here'))
        self.assertEqual(cfg.weights, '/w')
        os.environ['AF3_WEIGHTS'] = '/override'                     # --weights still wins
        self.assertEqual(Config().weights, '/override')
        write_settings(default_dir=None)                            # "home" in af3 setup
        self.assertEqual(read_settings(), {'weights': '/w'})
        self.assertIsNone(Config().results_base)


class TestSetupPath(unittest.TestCase):
    """af3 setup makes ~/bin visible to non-login shells via one guarded ~/.bashrc line."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self._home = os.environ.get('HOME')
        os.environ['HOME'] = self.tmp

    def tearDown(self):
        if self._home is None:
            os.environ.pop('HOME', None)
        else:
            os.environ['HOME'] = self._home

    def test_bashrc_line_added_once_and_existing_content_kept(self):
        from af3fasta.cli import BASHRC_LINE, ensure_bin_on_path
        rc = os.path.join(self.tmp, '.bashrc')
        with open(rc, 'w') as f:
            f.write('alias ll="ls -l"')                        # no trailing newline
        self.assertEqual(ensure_bin_on_path(), rc)
        self.assertIsNone(ensure_bin_on_path())                # second run: no change
        text = open(rc).read()
        self.assertTrue(text.startswith('alias ll="ls -l"\n'))
        self.assertEqual(text.count(BASHRC_LINE), 1)


class TestSymlinkedFolders(unittest.TestCase):
    """A results folder reached through a symlink (e.g. ~/group_folder -> /n/lab/...) must be
    handed to the jobs as its real path: Singularity refuses to bind it otherwise."""

    def test_jobs_only_see_real_paths(self):
        from af3fasta.common import read_env_file
        from af3fasta.layout import Layout
        from af3fasta.submit import write_env
        tmp = tempfile.mkdtemp()
        real = os.path.join(tmp, 'lab_storage')
        os.makedirs(os.path.join(real, 'inputs'))
        link = os.path.join(tmp, 'group_folder')
        os.symlink(real, link)
        lay = Layout(os.path.join(link, 'af3_results'))
        self.assertEqual(lay.out, os.path.join(os.path.realpath(real), 'af3_results'))
        self.assertTrue(lay.cache.startswith(lay.out))
        lay.make_dirs()
        env_file = os.path.join(tmp, 'env.sh')
        write_env(env_file, Config(), lay, 'run1', 5, {os.path.join(link, 'inputs')})
        env = read_env_file(env_file)
        for k in ('AF3_OUT', 'AF3_CACHE', 'AF3_PIPE', 'AF3_REPO', 'AF3_CONFIG'):
            self.assertEqual(env[k], os.path.realpath(env[k]), k)
        self.assertEqual(env['AF3_BINDS'], os.path.join(os.path.realpath(real), 'inputs'))


class TestMsaReuse(unittest.TestCase):
    """Finding MSAs searched before (other results folders, --msa-from, AF3 output)."""
    PARTNER = 'MEGPLSVFGDRSTGETIRSQNVMAAASIANIVKSSLGPVGLDKMLVDDIGDVTITNDGATILKLLEVEHPAAKVLCELADLQDKEVGDGTTSVVIIAAE'
    CLIENT = 'MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQER'

    def setUp(self):
        import json
        self.json = json
        self.tmp = tempfile.mkdtemp()
        self._home = os.environ.get('HOME')
        os.environ['HOME'] = os.path.join(self.tmp, 'home')       # registry goes to ~/.af3fasta
        self.key_partner = cache_key('protein', self.PARTNER)
        self.key_client = cache_key('protein', self.CLIENT)

    def tearDown(self):
        if self._home is None:
            os.environ.pop('HOME', None)
        else:
            os.environ['HOME'] = self._home

    def chain_doc(self, seq, msa='>query\n{}\n'):
        return {'protein': {'id': 'A', 'sequence': seq, 'unpairedMsa': msa.format(seq) if msa else msa,
                            'pairedMsa': '', 'templates': []}}

    def old_results(self, name='old_results'):
        """A results folder whose cache holds a finished search of the shared partner."""
        from af3fasta.msa_reuse import write_cache_entry
        folder = os.path.join(self.tmp, name)
        cache = os.path.join(folder, '_pipeline', 'msa_cache')
        write_cache_entry(cache, self.key_partner, 'protein', self.chain_doc(self.PARTNER)['protein'], 'test')
        return folder, cache

    def plan(self, out, msa_from=(), remembered=True):
        from af3fasta.layout import Layout
        from af3fasta.msa_reuse import MsaFinder
        from af3fasta.submit import msa_needs
        preds = load('>partner\n{}\n>client\n{}\n'.format(self.PARTNER, self.CLIENT))[0]
        lay = Layout(out)
        finder = MsaFinder(msa_from, remembered=remembered, exclude=lay.cache)
        return lay, preds, msa_needs(preds, lay, set(), finder)

    def test_msa_from_results_folder(self):
        old, _ = self.old_results()
        out = os.path.join(self.tmp, 'new_results')
        lay, _, msa = self.plan(out, [old], remembered=False)
        self.assertEqual(set(msa.found), {self.key_partner})
        self.assertEqual(set(msa.new), {self.key_client})
        self.assertEqual(msa.found[self.key_partner][1].origin, old)
        self.assertFalse(os.path.exists(out))                      # planning (af3 check) writes nothing

    def test_msa_from_parent_folder(self):
        self.old_results(os.path.join('project', 'batch1', 'af3_results'))
        _, _, msa = self.plan(os.path.join(self.tmp, 'new'), [os.path.join(self.tmp, 'project')], False)
        self.assertEqual(set(msa.found), {self.key_partner})

    def test_remembered_results_folders_need_no_flag(self):
        from af3fasta.msa_reuse import remember_cache
        _, cache = self.old_results()
        _, _, msa = self.plan(os.path.join(self.tmp, 'new_results'))
        self.assertEqual(set(msa.found), set())                     # not remembered yet
        remember_cache(cache)
        remember_cache(cache)
        _, _, msa = self.plan(os.path.join(self.tmp, 'new_results'))
        self.assertEqual(set(msa.found), {self.key_partner})

    def test_af3_output_json_and_empty_msa_is_not_reused(self):
        out_dir = os.path.join(self.tmp, 'plain_af3', 'partner_client')
        os.makedirs(out_dir)
        with open(os.path.join(out_dir, 'partner_client_data.json'), 'w') as f:
            self.json.dump({'name': 'x', 'dialect': 'alphafold3', 'version': 2, 'modelSeeds': [1],
                            'sequences': [self.chain_doc(self.PARTNER), self.chain_doc(self.CLIENT, msa='')]}, f)
        _, _, msa = self.plan(os.path.join(self.tmp, 'new'), [os.path.join(self.tmp, 'plain_af3')], False)
        self.assertEqual(set(msa.found), {self.key_partner})            # client had "no MSA" on purpose
        self.assertEqual(msa.found[self.key_partner][1].kind, 'json')

    def test_adopt_makes_entry_assemble_can_read(self):
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'jobs'))
        from assemble import cached_chain
        from af3fasta.msa_reuse import adopt
        old, _ = self.old_results()
        json_dir = os.path.join(self.tmp, 'plain_af3')
        os.makedirs(json_dir)
        with open(os.path.join(json_dir, 'x_data.json'), 'w') as f:
            self.json.dump({'sequences': [self.chain_doc(self.CLIENT)]}, f)
        lay, _, msa = self.plan(os.path.join(self.tmp, 'new'), [old, json_dir], False)
        self.assertEqual(set(msa.found), {self.key_partner, self.key_client})
        failed = adopt(lay.cache, {k: s for k, (c, s) in msa.found.items()},
                       {k: c for k, (c, s) in msa.found.items()})
        self.assertEqual(failed, {})
        self.assertTrue(lay.msa_done(self.key_partner) and lay.msa_done(self.key_client))
        self.assertEqual(cached_chain(lay.cache, 'protein', self.PARTNER)['sequence'], self.PARTNER)
        self.assertTrue(cached_chain(lay.cache, 'protein', self.CLIENT)['unpairedMsa'])
        _, _, again = self.plan(lay.out, remembered=False)
        self.assertEqual((set(again.cached), set(again.new)), ({self.key_partner, self.key_client}, set()))

    def test_bad_msa_from_path(self):
        from af3fasta.msa_reuse import MsaFinder, MsaSourceError
        with self.assertRaises(MsaSourceError):
            MsaFinder([os.path.join(self.tmp, 'does_not_exist')])
        os.makedirs(os.path.join(self.tmp, 'empty'))
        with self.assertRaises(MsaSourceError):
            MsaFinder([os.path.join(self.tmp, 'empty')])
        with self.assertRaises(MsaSourceError):                    # a FASTA is not an MSA source
            MsaFinder([fasta('>x\n{}\n'.format(UBQ))])

    def test_each_cache_listed_once_and_own_cache_never_a_source(self):
        from af3fasta.msa_reuse import MsaFinder, remember_cache
        old, cache = self.old_results()
        remember_cache(cache)
        finder = MsaFinder([old, cache], exclude=None)
        self.assertEqual([c for c, _ in finder.caches], [cache])
        self.assertEqual(MsaFinder([old], exclude=cache).caches, [])


if __name__ == '__main__':
    unittest.main()
