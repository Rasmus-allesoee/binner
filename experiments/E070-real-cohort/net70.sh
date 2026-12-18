#!/usr/bin/env bash
# E070: which external hosts does the VM reach? (a diagnostic, no downloads beyond headers)
for i in 1 2 3; do
  for u in https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR18491279\&result=read_run\&fields=fastq_md5\&format=tsv \
           https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR184/079/SRR18491279/SRR18491279_1.fastq.gz \
           ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR184/079/SRR18491279/ \
           https://zenodo.org/api/records/14897628 https://doi.org/10.5281/zenodo.14897628 \
           https://opendata.mmseqs.org/metabuli/ https://steineggerlab.s3.amazonaws.com/ https://github.com/ \
           https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc=SRR18491279 https://sra-pub-run-odp.s3.amazonaws.com/; do
    r=$(curl -sS -o /dev/null --max-time 20 -r 0-999 -w '%{http_code} %{remote_ip} %{time_total}s' "$u" 2>&1 | tr '\n' ' ')
    echo "try $i  $u  -> $r"
  done
  sleep 20
done
ip -4 addr show | grep inet; ip link | grep mtu; curl -s --max-time 10 https://ifconfig.me; echo
