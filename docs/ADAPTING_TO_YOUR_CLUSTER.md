# Adapting the pipeline to your cluster

This is written for the computational person who sets the pipeline up for wet-lab colleagues. The goal is that your users get the same two commands (`af3 file.fasta`, `af3 status`), and you touch only one config file.

## 1. What you need

- **Slurm**, with `sbatch`, `squeue`, `sacct`, `scancel` and `scontrol` on the login node.
  - Compute nodes must be allowed to submit jobs, which most clusters allow. This is used only for the automatic out-of-memory retry.
- **Python 3.6+** on login and compute nodes: the system `python3` is enough. No packages are needed outside the container.
- **An AlphaFold 3 Singularity/Apptainer image**, either:
  - built from the [official Dockerfile](https://github.com/google-deepmind/alphafold3/blob/main/docker/Dockerfile), or
  - from [FASRC's definition file](https://github.com/fasrc/User_Codes/blob/master/Applications/AlphaFold/alphafold_v3.def).
  - Tested with AF3 3.0.1.
- **The AF3 genetic databases** (`fetch_databases.sh`, ~630 GB), ideally on SSD.
- **GPUs with compute capability ≥ 8.0** (Ampere or newer).
- **Model weights:** each user downloads their own (`af3 setup`). Google's terms do not allow redistributing them.

## 2. Make a config file

```bash
cp config/TEMPLATE_other_cluster.ini config/my_cluster.ini
$EDITOR config/my_cluster.ini
export AF3_CONFIG=$PWD/config/my_cluster.ini     # e.g. in /etc/profile.d or a module file
af3 setup                                        # checks container + databases, downloads weights
af3 check examples/                              # dry run: parsing, token counts, chosen GPUs
```

Every cluster-specific value lives in the config: paths, partitions, accounts, resources, GPU tiers. Nothing else in the repository needs to change for a typical Slurm site.

## 3. GPU tiers: the one thing worth calibrating

Each `[gpu.NAME]` section is a GPU class. A prediction goes to the first tier that meets all three conditions:
- its **padded** token count is within `max_tokens`,
- its estimated run time fits `max_time`,
- you have a free slot in `max_jobs`.

If a job still runs out of memory, `jobs/gpu_job.sh` notices (`RESOURCE_EXHAUSTED` in the log) and calls `python3 -m af3fasta escalate`. That resubmits the prediction to the next tier with a larger `max_tokens`, and the final summary job waits for the new job too. A slightly optimistic `max_tokens` therefore costs a few minutes, not a failed run.

To calibrate a new GPU type:
1. Make a FASTA file whose padded size lands where you want to test, e.g. a 600-aa protein with `copies=3` (1800 tokens → 2048 bucket).
2. Optionally reuse an existing MSA: `af3 import-msa --out calib some_af3_output_data.json`.
3. Force the tier with `af3 calib.fasta --out calib --gpu NAME`.
4. `grep "Running model inference" calib/_pipeline/logs/*.log` gives the seconds per seed. Divide by the A100 numbers in `af3fasta/plan.py` to get `speed`.

Measured on FASRC (AF3 3.0.1, 5 diffusion samples, 10 recycles):

| GPU | padded tokens | per seed | result |
|---|---|---|---|
| A100 3g.20gb MIG | 1024 | ~3 min | OK |
| A100 3g.20gb MIG | 1536 | ~6 min | OK |
| A100 3g.20gb MIG | 2048 | 11.6 min | OK (job peak CPU RAM 5.5 GB) |
| A100 3g.20gb MIG | 2560 | — | out of memory (asks for an 18.6 GiB block) |
| A100 80GB | 5120 | ~43 min (AF3 docs) | OK |

## 4. How the pieces fit

```
af3                        bash wrapper: finds python3, runs `python3 -m af3fasta`
af3fasta/                  login-node code (stdlib only, Python 3.6+)
  cli.py                   commands: run / check / status / cancel / setup / summary / import-msa
  inputs.py                FASTA + AF3-JSON parsing, validation, token counting (CCD table in data/)
  plan.py                  run-time model, tier selection, packing predictions into GPU jobs
  submit.py                writes inputs + run settings, submits the Slurm jobs, OOM escalation
  msa_reuse.py             finds MSAs searched before (earlier results folders, --msa-from)
  manage.py                status / cancel / summary.csv
  slurm.py                 sbatch/squeue/sacct wrappers  <- the only scheduler-specific Python
  config.py, layout.py     config loading; where files live inside a results folder
jobs/                      what runs on compute nodes
  msa_job.sh               CPU array task: AF3 data pipeline for ONE unique chain -> MSA cache
  gpu_job.sh               GPU: assemble.py -> run_alphafold --norun_data_pipeline -> postprocess.py
  summary_job.sh           CPU: summary.csv; its Slurm --mail-type is the "results ready" email
  assemble.py              (in container) fills cached MSAs/templates into the input JSON
  postprocess.py           (in container) report.txt, pae.png, metrics, best_models/ copy
config/*.ini               site settings
data/ccd_heavy_atoms.tsv.gz   CCD codes + heavy-atom counts (data/make_ccd_table.py rebuilds it)
```

Design choices:
- **The MSA search runs once per unique chain sequence, on CPU, cached by sequence hash.**
  - This is valid because AF3 searches every chain independently and pairs MSAs across chains only at featurisation, from each chain's `pairedMsa`.
  - So a protein predicted with ten different partners is searched once, and all chains of a complex are searched in parallel.
  - Searches are also reused across a user's results folders (remembered in `~/.af3fasta/msa_caches.txt`) and from `--msa-from` paths, and are linked or copied into the current cache at submission.
  - Set `msa_cache` in the config to a shared group folder to reuse searches across users.
- **GPU jobs depend only on the MSA tasks they need** (`afterany:ARRAY_TASK`).
  - A failed MSA does not cancel other predictions. The GPU job marks just that prediction FAILED, with a pointer to the log.
- **Rerunning the same command is always safe:**
  - finished predictions (same input hash) are skipped,
  - queued ones are not submitted twice,
  - interrupted outputs are moved to `_pipeline/old/`.
- **Status is file-based** (`_pipeline/state/NAME.json` + `.status`), checked against `squeue`/`sacct`.
- **Container-only code (`jobs/*.py`) needs nothing beyond the AF3 image** (numpy). The PAE image uses a ~20-line PNG writer, so matplotlib is not needed.

## 5. Common changes

| want | change |
|---|---|
| account / QOS on every job | `[slurm] extra_sbatch = --account=X --qos=Y` |
| pin a GPU model | `[gpu.NAME] extra_sbatch = --constraint=a100` |
| preemptible GPU partition | add a tier with that partition and `extra_sbatch = --requeue`. Jobs resume safely, but an interrupted prediction restarts from its beginning. |
| no email | `[slurm] mail_type = NONE` (users: `--no-email`) |
| more seeds by default | `[defaults] seeds = 5` |
| Apptainer | `[alphafold] runtime = apptainer` |
| another scheduler (PBS, LSF) | rewrite `af3fasta/slurm.py`, the submission options in `submit.py`, and the three `SLURM_*` variables the job scripts read (`SLURM_ARRAY_TASK_ID`, `SLURM_JOB_ID`, `SLURM_CPUS_PER_TASK`) |
| featurise on CPU instead of the GPU node | AF3 featurises each seed (~0.5–1 min for ~1000–2000 tokens) on the GPU node before inference. With many seeds (≥10) it pays to move this into a CPU job (`featurisation.featurise_input` per seed, pickle the batches) and let the GPU job run only the model. Not done here because the default is 1 seed. |

## 6. Testing a change

```bash
python3 -m unittest discover -s tests -v       # parsing + planning, no cluster needed
af3 check examples/ --out /tmp/af3_check         # full planning against the live queue
af3 examples/01_monomer_ubiquitin.fasta --out ~/af3_test   # real end-to-end run (~30 min)
```
