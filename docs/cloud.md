# Cloud (Google Cloud)

How to use the project's Google Cloud resources safely. Rule 5 in AGENTS.md
applies: Free Trial credits only, every job stops its VM, and the owner is asked
before anything that could cost real money.

## Resources (2026-11-27)

| Resource | Details | Approximate cost |
| --- | --- | --- |
| Project | `project-d17bd588-df31-488f-b16`, zone `us-central1-a` | — |
| VM `dl-binner-cpu` | Ubuntu 24.04; e2-highmem-8 (8 vCPU, 64 GB) by default, resized per job by `run --machine-type` (for example n2-standard-32, 32 vCPU, 128 GB); usually stopped | about $0.36/hour (e2-highmem-8) or $1.55/hour (n2-standard-32) while running |
| Boot disk | 30 GB pd-standard; OS only, no project data | about $1.20/month |
| VM `dl-binner-c3d` (added 2026-12-11, E064) | Ubuntu 24.04; C3D machine types only (AMD Genoa), chosen per job with `BINNER_VM=c3d scripts/gcp.sh run --machine-type c3d-...`; gVNIC; usually stopped | Spot about $0.33/hour (c3d-standard-30) or $0.44/hour (c3d-highmem-30) while running |
| Its boot disk | 30 GB pd-balanced (C3D cannot boot from pd-standard) | about $3.00/month |
| C3D move (2026-12-16, E066) | Spot C3D in us-central1-a was reclaimed every 25–30 minutes for hours, so `dl-binner-c3d` was copied to **us-central1-f** through machine image `dl-binner-c3d-image` (same disk, network and service account). A new instance makes new SSH host keys on its first boot, so `~/.ssh/dl_binner_c3d_known_hosts` was re-pinned from its guest attributes. Let that first boot finish (`login:` on the serial port) before stopping it: a copy stopped seconds after creation kept empty host-key files, and sshd would not start. `gcp.sh` uses us-central1-f for it (`BINNER_C3D_ZONE` overrides), and the `dl-binner-c3d` ssh alias tunnels there. The old VM, its boot disk and the image were deleted on 2026-12-17 (the copy had run E066's jobs) | none |
| Bucket `gs://dl-binner-archive-167650584170` | about 397 GB (2026-11-30): dl_binner evidence archives and `keep-20261126/` (about 90 GB), the eight prepared CAMI II datasets under `binner/datasets/` (about 53 GB, 45 of it Oral's BAMs) and the read mirror of all five sites under `binner/reads/` (254 GB) | about $8/month |

There are no standing data disks. `scripts/gcp.sh run --disk-gb N` creates a
pd-standard disk for one job (500 GB is about $0.67/day) and deletes it after
the job. `--disk-type pd-balanced` is faster for I/O-heavy tools (SemiBin2's CSV
features) at $0.10/GB-month, about $0.04/hour for 300 GB. `--disk-type pd-ssd` is
the fastest ($0.17/GB-month, about $0.19/hour for 800 GB; E055 streams a 378 GB
reference database through it several times). pd-balanced and pd-ssd share the
region's SSD quota of 812 GB, and a disk's throughput grows with its size. Free Trial credits expire **2027-01-12**. The balance is only visible in the Cloud console
(Billing → Credits).

## The C3D VM (added 2026-12-11, E064)

C3D Spot capacity is about 2.7 times cheaper per vCPU than N2 Spot, and its AMD Genoa
cores are faster.

| Spot family (us-central1, billing catalog, 2026-12-11) | Per vCPU-hour | Per GB-hour |
| --- | ---: | ---: |
| N2 | $0.0190 | $0.00254 |
| C2D | $0.0142 | $0.00190 |
| C3D | $0.0071 | $0.00095 |

So a c3d-highmem-30 (30 vCPUs, 240 GB) costs about $0.44/hour, where an n2-highmem-32
costs $1.26/hour.

- **Why a second VM.** C3D needs gVNIC networking and cannot boot from or attach
  pd-standard disks, and an existing VM's network card cannot be changed.
- **How it was made.** `dl-binner-c3d` copies `dl-binner-cpu`'s setup:
  - the same network, subnet and IAP tag;
  - the same service account;
  - OS Login, blocked project keys and guest attributes;
  - shielded boot.

  It adds gVNIC and a 30 GB pd-balanced boot disk.
- **SSH.** Its alias is `ssh dl-binner-c3d`, whose host key is pinned in
  `~/.ssh/dl_binner_c3d_known_hosts`, read from the VM's guest attributes.
- **Using it.**
  - Every `scripts/gcp.sh` command acts on it when `BINNER_VM=c3d` is set.
  - `run` then takes C3D machine types only. **C3D has its own regional quota of 24
    vCPUs** (`CPUS_PER_VM_FAMILY`, which `regions describe` does not list), so the
    largest shapes that start are c3d-standard-16 and c3d-highmem-16 (16 vCPUs, 128 GB,
    about $0.24/hour as Spot). A c3d-*-30 needs a quota increase.
  - Job disks default to pd-balanced.
  - It takes no GPUs.
- **First job.** It installs pixi and the job's environments on the new boot disk,
  a few minutes once.
- **Lingering (found 2026-12-11).** The job runner turns on systemd lingering for the
  job user. Without it, an SSH session (`gcp.sh log`, `gcp.sh ssh`) started the user's
  systemd manager, the job's snap commands (`gcloud` is a snap) ran in its scopes, and
  when the last session closed the manager stopped and killed them. That cut off a 5 GB
  read upload in E064's first full job A.
- **The quota counts both VMs.** The 32-vCPU quota covers both, so run one at a time.
- **CAMI's PUBLISSO archive from this VM:** about 25 MB/s per stream and about
  77 MB/s with four streams at once (measured 2026-12-11).

## Billing and quotas (checked 2026-11-28)

**Billing.**
- The billing account was upgraded from the Free Trial to a paid account on
  2026-10-13, and billing is enabled on the project.
- Credits are spent first. Once they are used up, or expire on 2027-01-12,
  every charge goes to the owner's card. Rule 5 in AGENTS.md therefore
  matters: work within the credits, and ask the owner before anything that
  could cost real money.
- **Standing charges after 2027-01-12:** the boot disk (about $1.20/month) and
  the archive bucket (about $8/month from 2026-11-30, most of it the read mirror), plus anything left running. The
  owner decides before then whether to keep them or copy what matters and
  delete them.
- **Guardrails:**
  - The runner stops the VM itself and enforces a maximum runtime. Job disks
    are deleted by default.
  - A billing budget with email alerts on charges after credits is the
    owner's to set (console: Billing → Budgets & alerts). It warns but does
    not stop spending. The Budget API is disabled for this project, so
    budgets cannot be read from here.
  - A hard spending cap (a budget that disables billing automatically) is
    possible, but it stops every resource and can lose data. We do not use
    one.

**Quotas** (read with `scripts/gcp.sh gcloud compute regions describe
us-central1` and `... project-info describe`):

| Quota | Limit |
| --- | ---: |
| vCPUs running at once, all regions (`CPUS_ALL_REGIONS`) | 32 |
| us-central1 vCPUs by family: N2 / E2 / N2D / C2 | 200 / 24 / 16 / 8 |
| GPUs at once, all regions (`GPUS_ALL_REGIONS`) | 1 (T4 or L4 quota 1 each; A100 0) |
| VM instances in us-central1 | 24 |
| Standard and SSD persistent disk in us-central1 | 4,096 GB and 812 GB |

So at most 32 vCPUs can run at once (for example one n2-standard-32, or
several smaller VMs), plus one GPU.

## Access

- **gcloud** lives outside both repos, in `~/.config/binner-gcp/`: the SDK and a
  private config with the owner's login. Use `scripts/gcp.sh gcloud ...`, which
  sets the right config and project.
- **Download checks** (fixed 2026-12-05, E057). gcloud checks every download's
  CRC32C. Its fast helper, `gcloud-crc32c`, is an unsigned binary, so macOS
  blocks it: a "gcloud-crc32c Not Opened" dialog appears on each download,
  then downloads of composite objects fail (large files uploaded from the VM
  carry only a CRC32C). `scripts/gcp.sh` therefore switches the helper off.
  It runs gcloud on a Python with `google-crc32c`'s C library, from a small
  cached `pixi exec` environment, so checks stay on and fast. Download through
  `scripts/gcp.sh gcloud storage ...`, not a bare `gcloud`. If the dialog
  appears, click **Done**, not Move to Bin.
  A Homebrew `gcloud` on the PATH also hung mid-download and left a partial
  file with a wrong MD5 (E069): check MD5s of large downloads.
- **SSH:** `ssh dl-binner-gcp` (alias in `~/.ssh/config`). It runs through an
  IAP tunnel, so the VM needs no open SSH port, and its host key is pinned.
  The VM must be running.
- `scripts/gcp.sh status | start | stop | ssh` cover the everyday actions.
  `start` sets a runtime limit (default 8 hours; `start 3` for 3 hours) and
  resets the machine to e2-highmem-8 (`start 3 n2-standard-32` for a bigger
  one), so a forgotten interactive VM stops itself and never runs large by
  accident.
- On the VM, the runner keeps a clone of this repo in `~/binner` and pixi in
  `~/.pixi`, both on the boot disk. `/srv/dl_binner` no longer exists.

## Running a job: `scripts/gcp.sh run`

A job is one shell command run unattended on the VM, at a commit that is
already pushed to GitHub. Example:

```bash
scripts/gcp.sh run --machine-type n2-standard-32 --disk-gb 100 --max-hours 3 --label pilot -- pixi run -e prep bash scripts/pilot-mapping.sh
```

What happens, step by step:
1. **On the Mac**, the script:
   - checks the VM is stopped;
   - deletes leftover job disks;
   - sets the machine type and a platform runtime limit (maximum hours plus
     15 minutes, enforced by Google even if the VM hangs);
   - creates the data disk if one was asked for;
   - starts the VM.
2. **It copies** `scripts/vm-job.sh` and a small `job.env` to
   `/var/tmp/binner-jobs/<job id>/` on the VM, and starts the job with
   `systemd-run`. The job keeps going after the Mac disconnects, so you can
   close the laptop.
3. **On the VM**, `vm-job.sh`:
   - schedules a power-off at the maximum runtime;
   - holds OS updates for the boot;
   - formats and mounts the data disk at `/mnt/data`;
   - installs the pinned pixi if missing;
   - checks out the commit in `~/binner`;
   - runs the command as your user. The command sees `$BINNER_DATA` (the
     disk), `$BINNER_JOB_ID` and `$BINNER_BUCKET`.
4. **Whatever happens** (success, failure, or the time limit), the VM:
   - writes `status.json` with the exit code;
   - copies `job.log` and `status.json` to
     `gs://dl-binner-archive-167650584170/binner/jobs/<job id>/`;
   - unmounts the disk;
   - powers off.
5. **The VM's service account cannot delete disks**, so the Mac deletes the
   job disk after the VM has stopped. `wait`, `reap` and the next `run` do
   it, and `status` warns about leftovers. `--keep-disk` protects a disk you
   still need.

Useful commands while a job runs or after it:
- `scripts/gcp.sh log <job id>`: the log, live through SSH while running,
  from the bucket after.
- `scripts/gcp.sh wait <job id>`: blocks until the VM stops, deletes the job
  disk and prints the result. `run --wait` does the same in one go.
- `scripts/gcp.sh jobs`: recent jobs and their exit codes.

Two traps (E057, 2026-12-05):
- `run -- COMMAND` passes COMMAND to the VM as words that are split again
  there, so quoting inside it is lost and a quoted `bash -c '...'` does not
  run as written. Put anything with quotes or pipes in a script in the repo
  and run that script.
- The VM image has no compilers or `ar`. Building native code there takes a
  toolchain from conda-forge (`pixi exec -s rust -s c-compiler -s
  cxx-compiler -s binutils`), with CC, CXX and AR named explicitly, because
  `pixi exec` does not activate the environment. Examples:
  `experiments/E057-strain-aware-depth/build-strobealign-em.sh`.

One job runs at a time, because there is one VM. Keep outputs worth keeping
by copying them to the bucket inside the command (`gcloud storage cp ...
"$BINNER_BUCKET/binner/..."`), because job disks are deleted.

**Tested 2026-11-28** on e2-highmem-8. All three test jobs stopped the VM
themselves and put their logs in the bucket:
- a successful job with a 10 GB disk (exit 0; disk formatted, mounted,
  written and deleted);
- a failing job (exit 3 recorded);
- a job that hit its 6-minute maximum. The command was stopped after 3
  minutes (exit 124), then the log was uploaded and the VM powered off.

The first time-limit test lost its log: the snap-packaged `gcloud` refuses to
start once a shutdown has begun. The wrapper therefore ends the command 3–5
minutes before the power-off, and uploads with `curl` and the VM's own access
token. The power-off and Google's runtime limit remain as backstops.

**Pilot, 2026-11-28** (numbers in [benchmarks.md](benchmarks.md)).
- *Download:* one Oral sample downloads in about 6–8 minutes at 11–14 MB/s.
  CAMI's server refuses byte ranges on a whole read file (HTTP 401), so
  scripts fetch its 1 GiB segments and check each segment's MD5.
- *Mapping* that sample with strobealign `--aemb` on n2-standard-32 takes
  about 1 minute against its own assembly and 2.7 minutes against the
  10-sample Oral concatenation.
- *Cost:* the whole step 4 session used about $1–2 of credits.

**GPU jobs** (added 2026-11-29 for COMEBin; first run in E048, 2026-12-02).
Attaching and removing the T4 work. The VM is stopped with the T4 still
attached, which costs nothing while it is stopped. The next job without
`--gpu` removes it.
- `run --gpu nvidia-tesla-t4 --machine-type n1-standard-16` attaches one T4 to
  the same VM for that job. GPUs need an N1 machine type and the maintenance
  policy TERMINATE (no live migration), which the runner sets. The next job
  without `--gpu` removes the GPU (through the Compute API, because gcloud
  cannot set zero accelerators) and restores live migration.
- The L4 is faster, but it needs a G2 machine type, which cannot boot from
  this VM's pd-standard disk. The quota allows one GPU at a time.
- Price: an n1-standard-16 with a T4 costs about $1.11/hour (T4 about
  $0.35/hour).
- *NVIDIA driver:* installed on the boot disk by E048's job script
  (`experiments/E048-close-m1-comebin/vm-comebin.sh`, Ubuntu's packages): the
  open kernel module 620.70.06 for kernel 7.0.0-1018-gcp. A kernel update
  needs the matching `linux-modules-nvidia-620-server-open-<kernel>` package,
  which that script installs. CUDA itself comes from the `comebin` pixi
  environment (PyTorch 2.13 built for CUDA 12.9); E048 confirmed that PyTorch
  sees the T4. With that environment installed, the 30 GB boot disk has
  6.6 GB free. SemiBin2 and VAMB use CPU builds: E046 found their training is
  bound by single-threaded Python.
- *Stockouts:* us-central1-a had no free on-demand T4 for over 3 hours on
  2026-11-29 and again on 2026-12-02 ("not enough resources"). A Spot T4 was
  free on 2026-12-02 but was preempted within minutes. Starting simply fails,
  costing nothing. A GPU job that must run should use another zone, which
  needs a VM there (D027).

**Spot VMs** (added 2026-12-02, D026). `run --spot` runs the job as a Spot VM.
- *Prices* (us-central1, measured on Google's Spot price page 2026-12-02):

  | Machine | On-demand | Spot |
  | --- | ---: | ---: |
  | n2-standard-32 | $1.55/hour | $0.93/hour |
  | n2-highmem-32 (256 GB) | $2.10/hour | $1.26/hour |
  | n2-standard-16 | $0.78/hour | $0.47/hour |
  | n1-standard-16 with a T4 | $1.11/hour | $0.62/hour |
  | e2-highmem-8 | $0.36/hour | $0.22/hour |

  The n2-highmem-32 row comes from Google's Cloud Billing Catalog API
  (2026-12-05): N2 Spot costs $0.01896 per vCPU-hour and $0.002542 per
  GiB-hour of memory. The Spot price page is too large to fetch as text, so
  query the catalog with `gcloud auth print-access-token` (service
  `6F81-5844-456A`, Compute Engine). pd-ssd costs $0.17 per GiB-month, so an
  800 GB job disk costs about $0.19/hour. E056 got a Spot n2-highmem-32 at
  once and ran it 2.6 hours without a preemption.
  Metabuli with GTDB R226 also fits a c3d-highmem-16 (128 GB; `--max-ram 108`,
  74 GB used) with a 780 GB pd-ssd job disk, inside the C3D and SSD quotas;
  the database download takes about 12 minutes (E069).

- *Preemption:* Google may stop a Spot VM at any time. The VM then powers off
  like any job end, and `wait` prints `PREEMPTED` if Compute Engine recorded a
  preemption after the job started; run the job again (on-demand if it keeps
  happening). On 2026-12-21 Spot C3D in us-central1-f was reclaimed three times in 24
  hours, twice an hour apart. Long stages should therefore resume: E072's encoder keeps
  per-epoch checkpoints and finished trainings in the stage cache, and its job script copies
  that cache to `binner/runs/E072/cache/` every 3 minutes and restores it at start.
- *Settings:* the runner sets the provisioning model, the matching
  `--preemptible` flag, maintenance policy TERMINATE and no automatic restart.
  Every job now runs without automatic restart, because a restarted VM would
  not resume its job.
- *Quotas:* Spot VMs use the normal 32-vCPU quota (there is no separate
  preemptible CPU quota), and one Spot T4 or L4.

## Rules for jobs

1. **Check the price.** Check the credit balance and estimate the full cost
   (VM hours, disks for their lifetime, network egress) before a large job.
   Record the estimate in the experiment note.
2. **Make it stop itself.** Run long jobs with `scripts/gcp.sh run` and a
   `--max-hours` that is generous but finite. Never start a long job by hand
   over SSH.
3. **Hold OS updates during jobs.** The runner masks the apt timers and
   unattended-upgrades for the boot, because Ubuntu's unattended-upgrades once
   restarted a running job mid-run. Do the same by hand
   (`sudo systemctl mask --runtime apt-daily.timer apt-daily-upgrade.timer`)
   for long interactive work.
4. **Log to files.** Every command writes its output to a log file on the VM,
   and the logs come back with the results.
5. **Clean up.** Archive results to the bucket (prepared inputs, metrics, bins;
   not BAMs, which can be regenerated). Two exceptions:
   - multi-split Oral's BAMs (`binner/datasets/cami2-oral/bam/`, 45 GB, about
     $0.90/month): the owner chose to keep them (2026-12-02), so COMEBin can
     still run (D027). If they are ever deleted, they can be remade from the
     read mirror;
   - the read mirror (`binner/reads/`, D025): CAMI's server gives about 8 MB/s,
     so a fresh download costs hours per site, while the mirror copies at
     hundreds of MB/s inside Google Cloud.
   Delete temporary disks. Confirm the VM is `TERMINATED`.

**Notes from E070 (2026-12-19).**
- *Public reads:* EBI's HTTPS and FTP throttle or corrupt transfers to our VMs (refused after
  one request; one FTP file arrived with the wrong MD5). NCBI's SRA mirror on AWS
  (`https://sra-pub-run-odp.s3.amazonaws.com/sra/<run>/<run>`, aria2c, then `fasterq-dump`)
  worked for eight runs; check each against ENA's base count. Ingress is free.
- *Two jobs at once:* C3D takes only SSD-class disks (pd-balanced, hyperdisk), and the
  region's SSD quota is 812 GB, so a large second disk must go on `dl-binner-cpu` as
  pd-standard. N2 Spot costs about 2.7 times C3D per vCPU (Metabuli on an n2-highmem-16 for
  five hours: about $3.2).
- *Caches on job disks die with them.* The CheckM2 cache (`$BINNER_RUNS/cache/checkm2/`) is
  on the job disk, so a later job rescores every bin. Copy it to the bucket when a later job
  will score overlapping bins.

## Archive bucket layout

- `e0NN/...`: dl_binner experiment evidence (read-only history).
- `keep-20261126/`: the E009 assembly and depth, the Oral depth and marker
  calls; see `README.txt` and `SHA256SUMS` there.
- New prefixes:
  - `binner/datasets/<id>/` for prepared inputs;
  - `binner/reads/<site>/S<n>.fq.gz` for every sample's MD5-checked
    interleaved reads as CAMI ships them, each with `S<n>.json` (source
    segments, MD5s, sha256, bytes), written by `binbench prepare --mirror-reads`;
  - `binner/runs/<run id>/` for outputs worth keeping;
  - `binner/baselines/<dataset>-<tool>-<UTC time>/` for a published tool's
    bins in our TSV format, its `baseline.json` and its log (written by
    `binbench baseline --upload`);
  - `binner/jobs/<job id>/` for every job's log and status (written by the
    VM's service account, which can create objects but not overwrite or
    delete them).
