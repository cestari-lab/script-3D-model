#!/bin/bash
#SBATCH --account=your_account_name
#SBATCH --job-name= Type_of_run
#SBATCH --time=06:00:00
#SBATCH --mem-per-cpu=2G
#SBATCH --cpus-per-task=15

module load python/3.11
virtualenv --no-download $SLURM_TMPDIR/env
source $SLURM_TMPDIR/env/bin/activate
pip install --no-index --upgrade pip

pip install --no-index -r  3D_Genomic_requirements.txt
### compute canada site to make requirement file #####
module load chrom3d
module load bedtools


# =============================================================================
# Leishmania 3D Genomics Pipeline — Extended Bins + FDR Filter
# =============================================================================
# Key parameters:
#   BIN_SIZE = 5000bp
#   Partial bins extended to 5000bp (telomeric contacts preserved)
#   INTRA NCHG: -m 10000 (single bead minimum distance)
#   INTER NCHG: -i flag
#   Filter: FDR (fdr_bh, logratio>=2, FDR<=0.01)
#   Beadwise mapping for both intra and inter
#   Chrom3D: -r 2.5 (Leishmania ~5um nucleus), -n 3000000
# =============================================================================
# Input:  WT_norm_scaled_clean.cool
# Output: model_fdr.cmm (3D genome model)
# =============================================================================

set -uo pipefail

# =============================================================================
# CONFIGURATION  edit before running
# =============================================================================
COOL_FILE="file_name.cool"
BIN_SIZE=5000
NCHG="processing_scripts/NCHG_hic/NCHG"
MAKEGTACK="processing_scripts/makeGtrack.py"
NCHG_FDR="processing_scripts/NCHG_fdr_oddratio_calc.py"

# NCHG parameters
INTRA_MIN_DIST=20000    # bead minimum distance
FDR_METHOD="fdr_bh"   # Benjamini-Hochberg FDR correction
LOG_RATIO=2            # log2(observed/expected) >= 2
FDR_THRESH=0.01        # FDR threshold

# Chrom3D parameters
CHROM3D_R=2.5          # nucleus radius for Leishmania 5um nucleus
CHROM3D_Y=0.15         # step size
CHROM3D_N=3000000      # iterations

# =============================================================================
# STEP 1 — Dump cool file
# =============================================================================
echo "======================================================"
echo " STEP 1: Dump cool file"
echo "======================================================"

cooler dump -t pixels --join ${COOL_FILE} > pixels.tsv

echo "Total contacts: $(wc -l < pixels.tsv)"
echo "Sample:"
head -3 pixels.tsv

# =============================================================================
# STEP 2 — Get chromosome boundaries
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 2: Chromosome boundaries"
echo "======================================================"

awk 'BEGIN{OFS="\t"}{
    if (!seen[$1] || $2 < min_s[$1]) min_s[$1] = $2
    if (!seen[$1] || $3 > max_e[$1]) max_e[$1] = $3
    if (!seen[$4] || $5 < min_s[$4]) min_s[$4] = $5
    if (!seen[$4] || $6 > max_e[$4]) max_e[$4] = $6
    seen[$1]=1; seen[$4]=1
}
END{ for (c in max_e) print c, min_s[c], max_e[c] }' \
pixels.tsv | sort -k1,1 > chrom_bounds.txt

echo "Chromosomes: $(wc -l < chrom_bounds.txt)"
cat chrom_bounds.txt

# =============================================================================
# STEP 3 — Extend partial bins + normalize scores + remove self
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 3: Extend partial bins + normalize scores"
echo "======================================================"

# Build extension map
awk -v bs=$BIN_SIZE 'BEGIN{OFS="\t"}{
    print $1, $2, $3
    print $4, $5, $6
}' pixels.tsv | sort -k1,1 -k2,2n | uniq | \
awk -v bs=$BIN_SIZE 'BEGIN{OFS="\t"}{
    len = $3 - $2
    if (len != bs){
        new_end = $2 + bs
        print $1, $2, $3, new_end
    }
}' > partial_bin_extensions.txt

echo "Partial bins to extend: $(wc -l < partial_bin_extensions.txt)"
cat partial_bin_extensions.txt

# Extend + normalize + remove self
awk -v bs=$BIN_SIZE 'BEGIN{OFS="\t"}
NR==FNR{
    key = $1":"$2":"$3
    extend[key] = $4
    next
}
{
    len1 = $3 - $2
    len2 = $6 - $5

    # Extend bin1 if partial
    key1 = $1":"$2":"$3
    if (key1 in extend) $3 = extend[key1]

    # Extend bin2 if partial
    key2 = $4":"$5":"$6
    if (key2 in extend) $6 = extend[key2]

    # Remove self-interactions AFTER extension
    if ($1==$4 && $2==$5 && $3==$6) next

    # Normalize score for partial bins (Option A)
    if (len1 != bs || len2 != bs)
        $7 = $7 * (bs/len1) * (bs/len2)

    # Round to integer for NCHG
    $7 = int($7 + 0.5)
    if ($7 < 1) $7 = 1

    print
}' partial_bin_extensions.txt pixels.tsv \
> pixels_extended.tsv

echo ""
echo "Original pixels:           $(wc -l < pixels.tsv)"
echo "Extended pixels:           $(wc -l < pixels_extended.tsv)"
echo "Self-interactions removed: $(( $(wc -l < pixels.tsv) - $(wc -l < pixels_extended.tsv) ))"
echo ""
echo "Verify no partial bins (should be 0):"
awk -v bs=$BIN_SIZE '($3-$2!=bs)||($6-$5!=bs)' \
    pixels_extended.tsv | wc -l

# =============================================================================
# STEP 4 — Define beads from extended pixels
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 4: Define beads from extended pixels"
echo "======================================================"

mkdir -p beads

awk 'BEGIN{OFS="\t"}{
    print $1, $2, $3
    print $4, $5, $6
}' pixels_extended.tsv | sort -k1,1 -k2,2n | uniq \
> beads/beads_extended.bed

echo "Total beads: $(wc -l < beads/beads_extended.bed)"
echo "Partial bins (should be 0):"
awk -v bs=$BIN_SIZE '($3-$2)!=bs' \
    beads/beads_extended.bed | wc -l
echo ""
echo "Sample:"
head -5 beads/beads_extended.bed

# =============================================================================
# STEP 5 — Split into intra and inter
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 5: Split intra and inter"
echo "======================================================"

mkdir -p bedpe_ext/intra bedpe_ext/inter

awk 'BEGIN{OFS="\t"}{
    if ($1 == $4)
        print >> ("bedpe_ext/intra/"$1".bedpe")
    else
        print >> ("bedpe_ext/inter/"$1"_"$4".bedpe")
}' pixels_extended.tsv

echo "Intra files:    $(ls bedpe_ext/intra/*.bedpe | wc -l)"
echo "Inter files:    $(ls bedpe_ext/inter/*.bedpe | wc -l)"
echo "Intra contacts: $(cat bedpe_ext/intra/*.bedpe | wc -l)"
echo "Inter contacts: $(cat bedpe_ext/inter/*.bedpe | wc -l)"

echo ""
echo "Verify no partial bins in intra (should be 0):"
awk -v bs=$BIN_SIZE \
    '($3-$2!=bs)||($6-$5!=bs)' \
    bedpe_ext/intra/*.bedpe | wc -l
echo "Verify no partial bins in inter (should be 0):"
awk -v bs=$BIN_SIZE \
    '($3-$2!=bs)||($6-$5!=bs)' \
    bedpe_ext/inter/*.bedpe | wc -l

# =============================================================================
# STEP 6 — INTRA NCHG
# -m 5000 = single bead minimum distance
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 6: INTRA NCHG (-m ${INTRA_MIN_DIST})"
echo "======================================================"

cat bedpe_ext/intra/LmxM379c_chr.*.bedpe \
    > D0_bead_interactions.intra.bedpe

echo "Intra contacts: $(wc -l < D0_bead_interactions.intra.bedpe)"

FULLPATH=$(realpath D0_bead_interactions.intra.bedpe)
${NCHG} -m ${INTRA_MIN_DIST} -p $FULLPATH \
    > D0_bead_interactions.intra.NCHG.out

echo "NCHG output: $(wc -l < D0_bead_interactions.intra.NCHG.out) lines"
echo ""
echo "Sample output:"
head -3 D0_bead_interactions.intra.NCHG.out

# FDR correction for intra
echo ""
echo "--- FDR correction intra ---"
python3 ${NCHG_FDR} \
    D0_bead_interactions.intra.NCHG.out \
    ${FDR_METHOD} ${LOG_RATIO} ${FDR_THRESH} \
    > D0_bead_interactions.intra.NCHG.fdr.sig

echo "Significant intra (FDR): $(wc -l < D0_bead_interactions.intra.NCHG.fdr.sig)"
echo ""
echo "Per chromosome:"
awk '{print $1}' D0_bead_interactions.intra.NCHG.fdr.sig | \
    sort | uniq -c | sort -k2,2

echo ""
echo "Bead coverage intra:"
python3 -c "
beads = set()
with open('D0_bead_interactions.intra.NCHG.fdr.sig') as f:
    for line in f:
        fields = line.strip().split()
        if len(fields) >= 6:
            beads.add(fields[0]+':'+fields[1])
            beads.add(fields[3]+':'+fields[4])
print(f'  {len(beads)}/6417 ({round(len(beads)/6417*100,1)}%)')
"

# =============================================================================
# STEP 7 — INTER NCHG
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 7: INTER NCHG"
echo "======================================================"

cat bedpe_ext/inter/LmxM379c_chr.*.bedpe \
    > D0_bead_interactions.inter.bedpe

echo "Inter contacts: $(wc -l < D0_bead_interactions.inter.bedpe)"

FULLPATH=$(realpath D0_bead_interactions.inter.bedpe)
${NCHG} -i -p $FULLPATH \
    > D0_bead_interactions.inter.NCHG.out

echo "NCHG output: $(wc -l < D0_bead_interactions.inter.NCHG.out) lines"

# FDR correction for inter
echo ""
echo "--- FDR correction inter ---"
python3 ${NCHG_FDR} \
    D0_bead_interactions.inter.NCHG.out \
    ${FDR_METHOD} ${LOG_RATIO} ${FDR_THRESH} \
    > D0_bead_interactions.inter.NCHG.fdr.sig

echo "Significant inter (FDR): $(wc -l < D0_bead_interactions.inter.NCHG.fdr.sig)"
echo ""
echo "Top chromosome pairs:"
awk '{print $1, $4}' D0_bead_interactions.inter.NCHG.fdr.sig | \
    sort | uniq -c | sort -rn | head -10

echo ""
echo "Bead coverage inter:"
python3 -c "
beads = set()
with open('D0_bead_interactions.inter.NCHG.fdr.sig') as f:
    for line in f:
        fields = line.strip().split()
        if len(fields) >= 6:
            beads.add(fields[0]+':'+fields[1])
            beads.add(fields[3]+':'+fields[4])
print(f'  {len(beads)}/6417 ({round(len(beads)/6417*100,1)}%)')
"

# Combined bead coverage
echo ""
echo "Combined bead coverage (intra + inter FDR):"
python3 -c "
beads = set()
for fname in ['D0_bead_interactions.intra.NCHG.fdr.sig',
              'D0_bead_interactions.inter.NCHG.fdr.sig']:
    with open(fname) as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 6:
                beads.add(fields[0]+':'+fields[1])
                beads.add(fields[3]+':'+fields[4])
print(f'  {len(beads)}/6417 ({round(len(beads)/6417*100,1)}%)')
"

# =============================================================================
# STEP 8 — Beadwise mapping for BOTH intra and inter
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 8: Beadwise mapping"
echo "======================================================"

# Intra beadwise
echo "--- Intra beadwise ---"
awk '{printf("%s\t%s\t%s\n",$1,($2+$3)/2,1+($2+$3)/2)}' \
    D0_bead_interactions.intra.NCHG.fdr.sig | \
    bedtools intersect -wao -a stdin -b beads/beads_extended.bed | \
    cut -f 4,5,6 > left.tmp

awk '{printf("%s\t%s\t%s\t%s\n",$4,($5+$6)/2,1+($5+$6)/2,$7)}' \
    D0_bead_interactions.intra.NCHG.fdr.sig | \
    bedtools intersect -wao -a stdin -b beads/beads_extended.bed | \
    awk '{printf("%s\t%s\t%s\t%s\n",$5,$6,$7,$4)}' > right.tmp

paste left.tmp right.tmp | \
    awk '$2!=$5' | \
    sort -u -k1,1 -k2,2n -k3,3n -k4,4 -k5,5n -k6,6n \
    > D0_bead_interactions.intra.fdr.beadwise.sig

rm left.tmp right.tmp
echo "Intra before: $(wc -l < D0_bead_interactions.intra.NCHG.fdr.sig)"
echo "Intra after:  $(wc -l < D0_bead_interactions.intra.fdr.beadwise.sig)"

# Inter beadwise
echo ""
echo "--- Inter beadwise ---"
awk '{printf("%s\t%s\t%s\n",$1,($2+$3)/2,1+($2+$3)/2)}' \
    D0_bead_interactions.inter.NCHG.fdr.sig | \
    bedtools intersect -wao -a stdin -b beads/beads_extended.bed | \
    cut -f 4,5,6 > left.tmp

awk '{printf("%s\t%s\t%s\t%s\n",$4,($5+$6)/2,1+($5+$6)/2,$7)}' \
    D0_bead_interactions.inter.NCHG.fdr.sig | \
    bedtools intersect -wao -a stdin -b beads/beads_extended.bed | \
    awk '{printf("%s\t%s\t%s\t%s\n",$5,$6,$7,$4)}' > right.tmp

paste left.tmp right.tmp | \
    sort -u -k1,1 -k2,2n -k3,3n -k4,4 -k5,5n -k6,6n \
    > D0_bead_interactions.inter.fdr.beadwise.sig

rm left.tmp right.tmp
echo "Inter before: $(wc -l < D0_bead_interactions.inter.NCHG.fdr.sig)"
echo "Inter after:  $(wc -l < D0_bead_interactions.inter.fdr.beadwise.sig)"

# =============================================================================
# STEP 9 — Merge intra + inter
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 9: Merge all significant contacts"
echo "======================================================"

cat D0_bead_interactions.intra.fdr.beadwise.sig \
    D0_bead_interactions.inter.fdr.beadwise.sig \
    | awk '$2!=-1 && $5!=-1' \
    | sort -k1,1 -k2,2n \
    > D0_bead_interactions.fdr.all.sig

echo "Intra beadwise:  $(wc -l < D0_bead_interactions.intra.fdr.beadwise.sig)"
echo "Inter beadwise:  $(wc -l < D0_bead_interactions.inter.fdr.beadwise.sig)"
echo "Total merged:    $(wc -l < D0_bead_interactions.fdr.all.sig)"

# Telomeric contact check
echo ""
echo "=== Telomeric contact check ==="
awk 'NR==FNR{
    min_s[$1]=$2
    max_e[$1]=$3
    next
}
{
    bs=5000
    is_telo1 = ($2<=min_s[$1]+bs || $3>=max_e[$1]-bs)
    is_telo2 = ($5<=min_s[$4]+bs || $6>=max_e[$4]-bs)
    if (is_telo1 || is_telo2) telo++
    else internal++
}
END{
    total = telo + internal
    print "Telomeric:", telo, "("int(telo/total*100)"%)"
    print "Internal:", internal, "("int(internal/total*100)"%)"
    print "Total:", total
}' chrom_bounds.txt D0_bead_interactions.fdr.all.sig

# Chromosomes with telomeric contacts
echo ""
awk 'NR==FNR{min_s[$1]=$2; max_e[$1]=$3; next}
{
    bs=5000
    if ($2<=min_s[$1]+bs || $3>=max_e[$1]-bs ||
        $5<=min_s[$4]+bs || $6>=max_e[$4]-bs){
        chrs[$1]=1; chrs[$4]=1
    }
}
END{print "Chromosomes with telomeric contacts:", length(chrs)}' \
chrom_bounds.txt D0_bead_interactions.fdr.all.sig

# =============================================================================
# STEP 10 — Generate GTrack
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 10: Generate GTrack"
echo "======================================================"

python makeGtrack_all_chr_2.py D0_bead_interactions.fdr.all.sig Known_loop.bed pixels_extended.tsv LmxM379c_all_chr_cis200000.gtrack


echo "Total beads:         $(grep -v '^#' D0_bead_interactions.fdr.gtrack | wc -l)"
echo "Beads with edges:    $(grep -v '^#' D0_bead_interactions.fdr.gtrack | awk '$NF!="."' | wc -l)"
echo "Beads without edges: $(grep -v '^#' D0_bead_interactions.fdr.gtrack | awk '$NF=="."' | wc -l)"

## Add loops with thier weight 
python3 makeGtrack_all_chr_with_loopwight.py D0_bead_interactions.fdr.all.sig Known_loop.bed pixels_extended.tsv your_final_withloop.gtrack


# Edge distribution
echo ""
echo "=== Edge distribution ==="
grep -v "^#" LmxM379c_all_chr_cis200000.gtrack | \
awk '{
    n = split($NF, a, ";")
    if ($NF == ".") n = 0
    print n
}' | \
awk 'BEGIN{s=0;n=0;max=0;min=999999}
{s+=$1; n++; if($1>max)max=$1; if($1<min)min=$1}
END{
    print "Min edges:", min
    print "Mean edges:", s/n
    print "Max edges:", max
}'

echo ""
echo "Sample GTrack:"
head -5 LmxM379c_all_chr_cis200000.gtrack

# =============================================================================
# STEP 11 — Run Chrom3D
# =============================================================================
echo ""
echo "======================================================"
echo " STEP 11: Run Chrom3D"
echo "======================================================"

sbatch chromo3D_job.sh ### this is run final 3D model 

echo ""
echo "======================================================"
echo " PIPELINE COMPLETE"
echo "======================================================"
echo ""
echo "Key output files:"
echo "  pixels_extended.tsv                          ← extended + normalized"
echo "  beads/beads_extended.bed                     ← all 5000bp beads"
echo "  D0_bead_interactions.intra.NCHG.out          ← raw intra NCHG"
echo "  D0_bead_interactions.inter.NCHG.out          ← raw inter NCHG"
echo "  D0_bead_interactions.intra.NCHG.fdr.sig      ← FDR intra"
echo "  D0_bead_interactions.inter.NCHG.fdr.sig      ← FDR inter"
echo "  D0_bead_interactions.intra.fdr.beadwise.sig  ← intra beadwise"
echo "  D0_bead_interactions.inter.fdr.beadwise.sig  ← inter beadwise"
echo "  D0_bead_interactions.fdr.all.sig             ← merged contacts"
echo "  D0_bead_interactions.fdr.gtrack              ← Chrom3D input"
echo "  model_fdr.cmm                                ← 3D model"
echo ""
echo "=== Final Summary ==="
echo "Total beads:         $(grep -v '^#' D0_bead_interactions.fdr.gtrack | wc -l)"
echo "Beads with edges:    $(grep -v '^#' D0_bead_interactions.fdr.gtrack | awk '$NF!="."' | wc -l)"
echo "Beads without edges: $(grep -v '^#' D0_bead_interactions.fdr.gtrack | awk '$NF=="."' | wc -l)"
echo "Intra contacts:      $(wc -l < D0_bead_interactions.intra.fdr.beadwise.sig)"
echo "Inter contacts:      $(wc -l < D0_bead_interactions.inter.fdr.beadwise.sig)"
echo "Total contacts:      $(wc -l < D0_bead_interactions.fdr.all.sig)"
echo "Chrom3D errors:      $(cat model_fdr.err)"
