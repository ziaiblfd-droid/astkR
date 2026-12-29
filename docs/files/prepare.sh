#!/usr/bin/env bash
# Run in an empty project directory with runs.csv. Linux / WSL, Bash 4+.
set -euo pipefail
threads=${THREADS:-4}
genome=reference/GRCm38.primary_assembly.genome.fa
tx=reference/gencode.vM25.transcripts.fa.gz
gtf=reference/gencode.vM25.annotation.gtf.gz
mkdir -p raw reference qc salmon/quant bigwig bam
rna=(SRR135216{83..90})
chip=(SRR13521810 SRR13521809)
fetch() {
    local url=$1 dest=$2
    if [[ ! -s "$dest" ]]; then
        curl -fL --retry 4 -C - -o "$dest.part" "$url"
        gzip -t "$dest.part"
        mv -n "$dest.part" "$dest"
    fi
}
case "${1:-help}" in
  reference)
    for f in "$gtf" "$tx" "$genome.gz"; do
        fetch "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/${f##*/}" "$f"
        gzip -t "$f"
    done ;;
  download|verify)
    # The ten fixed ENA rows contain no embedded commas.
    n=0
    while IFS=, read -r id title layout urls hashes sizes; do
        [[ "$id" =~ ^SRR13521(68[3-9]|690|809|810)$ ]] || exit 2
        IFS=';' read -ra links <<< "$urls"
        IFS=';' read -ra sums <<< "$hashes"
        for j in "${!links[@]}"; do
            link=${links[j]}
            dest="raw/${link##*/}"
            [[ "$link" == ftp.sra.ebi.ac.uk/vol1/fastq/* && "$dest" == raw/"$id"*.fastq.gz ]] || exit 2
            if [[ $1 == download ]]; then fetch "https://$link" "$dest"; fi
            printf '%s  %s\n' "${sums[j]}" "$dest" | md5sum -c -
            n=$((n+1))
        done
    done < <(tail -n +2 runs.csv | tr -d '"\r')
    [[ $n == 18 ]] ;;
  qc) fastqc --threads "$threads" --outdir qc raw/*.fastq.gz ;;
  rna)
    if [[ ! -f salmon/index/versionInfo.json ]]; then
        gzip -dc "$genome.gz" | awk '/^>/{print substr($1,2)}' > reference/decoys.txt
        gzip -dc "$tx" "$genome.gz" > reference/gentrome.fa
        salmon index -t reference/gentrome.fa -d reference/decoys.txt \
            -i salmon/index --gencode -p "$threads"
    fi
    for id in "${rna[@]}"; do
        dest="salmon/quant/$id"
        [[ ! -s "$dest/quant.sf" ]] || { echo "Already exists: $dest" >&2; exit 1; }
        salmon quant -i salmon/index -l A -1 "raw/${id}_1.fastq.gz" \
            -2 "raw/${id}_2.fastq.gz" --validateMappings --seqBias --gcBias \
            -p "$threads" -o "$dest"
    done ;;
  chip)
    if [[ ! -s "$genome" ]]; then
        gzip -dc "$genome.gz" > "$genome.part"
        mv -n "$genome.part" "$genome"
    fi
    if [[ ! -f reference/mm10.1.bt2 && ! -f reference/mm10.1.bt2l ]]; then
        bowtie2-build --threads "$threads" "$genome" reference/mm10
    fi
    for id in "${chip[@]}"; do
        [[ ! -s "bigwig/$id.bw" ]] || { echo "Already exists: $id.bw" >&2; exit 1; }
        bowtie2 -x reference/mm10 -U "raw/$id.fastq.gz" -p "$threads" \
            2> "qc/$id.align.log" | samtools view -u -q 30 -F 2308 - \
            | samtools sort -o "bam/$id.bam" -
        samtools index "bam/$id.bam"
        samtools flagstat "bam/$id.bam" > "qc/$id.filtered.txt"
        bamCoverage -b "bam/$id.bam" -o "bigwig/$id.bw" \
            --binSize 5 --normalizeUsing CPM -p "$threads"
    done ;;
  *) echo 'Usage: bash prepare.sh reference|download|verify|qc|rna|chip' >&2; exit 2 ;;
esac
