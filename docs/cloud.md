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

## Free Trial limits (checked 2026-11-29)

Google's trial page (https://docs.cloud.google.com/free/docs/free-cloud-features)
sets these rules:
- *No GPUs.* A trial account cannot add GPUs to a VM.
- *No quota increases.* The regional CPU quota is the ceiling for how many
  vCPUs can run at once. Read it with `scripts/gcp.sh gcloud compute regions
  describe us-central1` (the `CPUS` line) before planning a second VM.
- *When the trial ends.* It ends when the credit is spent or the trial period
  ends (for us 2027-01-12), and the trial billing account closes. Resources
  keep running only if the account was upgraded before then. What happens to
  stored data (the archive bucket) after closing is not confirmed here.
  Decide before 2027-01-12 whether to upgrade to keep the bucket (about
  $2/month) or copy what matters elsewhere.
- *Upgrading* to a paid billing account removes these limits, keeps the
  remaining credits, and keeps resources running. Usage beyond the credits is
  then charged to the card. That is the owner's decision (AGENTS.md rule 5).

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
