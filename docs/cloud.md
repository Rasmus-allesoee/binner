# Cloud (Google Cloud)

How to use the project's Google Cloud resources safely. Rule 5 in AGENTS.md
applies: Free Trial credits only, every job stops its VM, and the owner is asked
before anything that could cost real money.

## Resources (2026-11-27)

| Resource | Details | Approximate cost |
| --- | --- | --- |
| Project | `project-d17bd588-df31-488f-b16`, zone `us-central1-a` | — |
| VM `dl-binner-cpu` | e2-highmem-8 (8 vCPU, 64 GB RAM), usually stopped | about $0.36/hour while running |
| Boot disk | 30 GB pd-standard; OS only, no project data | about $1.20/month |
| Bucket `gs://dl-binner-archive-167650584170` | about 90 GB; dl_binner evidence archives and `keep-20261126/` | about $1.80/month |

There are no data disks. Create one for a job (for example 200 GB pd-balanced,
about $0.66/day) and delete it when the job's outputs are archived. Free Trial
credits expire **2027-01-12**. The balance is only visible in the Cloud console
(Billing → Credits).

## Billing and quotas (checked 2026-11-29)

**Billing.**
- The billing account was upgraded from the Free Trial to a paid account on
  2026-10-13, and billing is enabled on the project.
- Credits are spent first. Once they are used up, or expire on 2027-01-12,
  every charge goes to the owner's card. Rule 5 in AGENTS.md therefore
  matters: work within the credits, and ask the owner before anything that
  could cost real money.
- **Standing charges after 2027-01-12:** the boot disk (about $1.20/month) and
  the archive bucket (about $1.80/month), plus anything left running. The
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
- **SSH:** `ssh dl-binner-gcp` (alias in `~/.ssh/config`). It runs through an
  IAP tunnel, so the VM needs no open SSH port, and its host key is pinned.
  The VM must be running.
- `scripts/gcp.sh status | start | stop | ssh` cover the everyday actions.
- On the VM, `/srv/dl_binner` no longer exists (its disk was deleted). Clone
  this repo from GitHub for new work.

## Rules for jobs

1. **Check the price.** Check the credit balance and estimate the full cost
   (VM hours, disks for their lifetime, network egress) before a large job.
   Record the estimate in the experiment note.
2. **Make it stop itself.** Run long jobs unattended with a self-stop: the job
   ends with `sudo shutdown -h now`, whether it succeeds or fails. A separate
   `sudo shutdown -h +<minutes>` sets the hard maximum runtime. Milestone 1 adds
   `scripts/gcp.sh run` to do this; until then, set both by hand.
3. **Hold OS updates during jobs.** Before releasing an unattended job, mask
   the apt timers for that boot (`sudo systemctl mask --runtime
   apt-daily.timer apt-daily-upgrade.timer`). Ubuntu's unattended-upgrades once
   restarted a running job mid-run. The runtime masks lapse at reboot.
4. **Log to files.** Every command writes its output to a log file on the VM,
   and the logs come back with the results.
5. **Clean up.** Archive results to the bucket (prepared inputs, metrics, bins;
   not reads or BAMs, which can be regenerated). Delete temporary disks. Confirm
   the VM is `TERMINATED`.

## Archive bucket layout

- `e0NN/...`: dl_binner experiment evidence (read-only history).
- `keep-20261126/`: the E009 assembly and depth, the Oral depth and marker
  calls; see `README.txt` and `SHA256SUMS` there.
- New prefixes: `binner/datasets/<id>/` for prepared inputs, and
  `binner/runs/<run id>/` for outputs worth keeping.
