#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# Run from 1_short_read_MMG with the hyddb environment active.
host=${1:?Usage: bash run_mmg_host_batch.sh HOST_FOLDER [THREADS]}
threads=${2:-8}
[[ $threads =~ ^[1-9][0-9]*$ ]] || { echo "Invalid thread count" >&2; exit 1; }
root=$PWD
meta=metadata/short_read_MMG_metadata.tsv
filter="$root/tidy_filter_diamond_funcgenes.sh"
batch="$root/batch_run"
ribo_ref=database/singlem_0.13.2_ribo14.tsv
func_db=database/greening_markers.dmnd
ribo_db=database/singlem_0.13.2_ribo14.dmnd

command -v diamond >/dev/null
command -v flock >/dev/null
for file in "$meta" "$filter" database/greening_markers.tsv "$func_db" "$ribo_db" "$ribo_ref"; do
    [[ -s $file && -r $file ]] || { echo "Missing or unreadable: $file" >&2; exit 1; }
done

# Select this host's samples. Check both FASTQs before starting the batch.
samples=$(awk -F '\t' -v host="$host" '
    NR == 1 {
        sub(/^\xef\xbb\xbf/, "", $1)
        for (i=1; i<=NF; i++) { sub(/\r$/, "", $i); col[$i]=i }
        if (!col["sample_id"] || !col["host_folder"] || !col["fastq_r1"] ||
            !col["fastq_r2"] || !col["nohost_read_count"]) exit 1
        next
    }
    { sub(/\r$/, "", $NF) }
    $(col["host_folder"]) == host {
        id=$(col["sample_id"]); reads=$(col["nohost_read_count"])
        if (id !~ /^[A-Za-z0-9_-]+$/ || id in seen || reads !~ /^[1-9][0-9]*$/ ||
            !$(col["fastq_r1"]) || !$(col["fastq_r2"])) exit 1
        seen[id]=1
        printf "%s\t%s\t%s\t%s\n", id, $(col["fastq_r1"]), $(col["fastq_r2"]), reads
    }
' "$meta")
[[ -n $samples ]] || { echo "No samples for host_folder=$host" >&2; exit 1; }
while IFS=$'\t' read -r sample r1 r2 reads; do
    [[ $r1 == /* && $r2 == /* && -r $r1 && -s $r1 && -r $r2 && -s $r2 && $r1 != "$r2" ]] ||
        { echo "Invalid FASTQs for $sample" >&2; exit 1; }
done <<< "$samples"

# The existing functional filter uses database/ and results/diamond/.
# Run it in an independent directory so the pilot files stay available.
mkdir -p "$batch"
if [[ ! -e $batch/database ]]; then
    ln -sT "$root/database" "$batch/database" 2>/dev/null || [[ -d $batch/database ]]
fi
[[ $batch/database -ef $root/database ]] || { echo "Unexpected batch database path" >&2; exit 1; }
cd "$batch"

align() {
    local db=$1 fq=$2 output=$3 fields=$4
    shift 4
    [[ -f $output ]] && return 0
    local -a columns
    read -r -a columns <<< "$fields"
    diamond blastx --db "$db" --query "$fq" --out "$output.part" \
        --threads "$threads" --max-target-seqs 1 --max-hsps 1 "$@" \
        --outfmt 6 "${columns[@]}" 2> "${output%.hits.tsv}.diamond.log"
    mv -- "$output.part" "$output"
}

while IFS=$'\t' read -r sample r1 r2 reads; do
    (
        func="results/diamond/$sample"
        ribo="results/ribosomal/$sample"
        mkdir -p "$func" "$ribo"
        flock -n 9 || { echo "$sample is already running" >&2; exit 1; }
        if [[ -f $func/.complete ]]; then
            echo "$sample complete, skipping"
            exit 0
        fi
        echo "$(date '+%F %T') $host $sample"

        for mate in 1 2; do
            fq=$r1
            [[ $mate == 2 ]] && fq=$r2
            align "$func_db" "$fq" "$func/R$mate.hits.tsv" \
                'qseqid sseqid pident length qcovhsp evalue bitscore' --id 50
            align "$ribo_db" "$fq" "$ribo/R$mate.hits.tsv" 'qseqid sseqid length bitscore'
        done
        bash "$filter" "$sample"

        # The ribosomal database has 14 families. Include all 14 in the mean.
        awk -F '\t' -v reads="$reads" '
            FILENAME == ARGV[1] {
                if (FNR == 1) next
                family[$1]=$2; aa[$1]=$3; markers[$2]=1
                next
            }
            {
                if (NF != 4 || !($2 in family) || aa[$2] <= 0) { failed=1; exit 1 }
                if ($3 < 40 || $4 < 40) next
                gene=family[$2]
                count[gene]++
                rpkm[gene]+=1e9/(3*aa[$2]*reads)
            }
            END {
                if (failed) exit 1
                print "marker\tpassed_reads\trpkm"
                for (gene in markers) printf "%s\t%d\t%.12g\n",gene,count[gene],rpkm[gene]
            }
        ' "$ribo_ref" "$ribo/R1.hits.tsv" "$ribo/R2.hits.tsv" > "$ribo/ribo14_rpkm.tsv"

        awk -F '\t' -v sample="$sample" '
            BEGIN { print "sample_id\tribosomal_markers_detected\tribosomal_passed_reads\tmean_ribosomal_rpkm" }
            NR > 1 { n++; detected+=($2>0); hits+=$2; total+=$3 }
            END {
                if (n!=14 || total<=0) exit 1
                printf "%s\t%d\t%.0f\t%.12g\n",sample,detected,hits,total/n
            }
        ' "$ribo/ribo14_rpkm.tsv" > "$ribo/ribo_qc.tsv"
        denominator=$(awk -F '\t' 'NR==2 {print $4}' "$ribo/ribo_qc.tsv")

        awk -F '\t' -v reads="$reads" -v denominator="$denominator" -v sample="$sample" '
            NR > 1 {
                if ($1 != sample || $5 <= 0) { failed=1; exit 1 }
                key=$3 SUBSEP $4
                count[key]+=$8
                rpkm[key]+=1e9*$8/(3*$5*reads)
            }
            END {
                if (failed) exit 1
                print "sample_id\tmarker\tsubtype\tpassed_reads\trpkm\tcopies_per_genome_equivalent"
                for (key in rpkm) {
                    split(key,label,SUBSEP)
                    printf "%s\t%s\t%s\t%.0f\t%.12g\t%.12g\n",sample,label[1],label[2],count[key],rpkm[key],rpkm[key]/denominator
                }
            }
        ' "$func/filtered_counts_by_reference.tsv" > "$func/normalized_abundance.tsv"
        touch "$func/.complete"
    ) 9>"$batch/$sample.lock"
done <<< "$samples"
