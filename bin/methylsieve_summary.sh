#!/usr/bin/env bash
#
# Turn methylsieve metrics into MultiQC custom content.
#
# Usage: methylsieve_summary.sh [-r region] [-k panel|control] [--] <sample> <summary.tsv> <mbias.tsv>
#
#   -r  region of interest the metrics cover (a target panel or a control contig): added to the file names,
#       MultiQC IDs and section titles. Without it, the metrics are for the whole BAM.
#   -k  kind of region, for the section titles (default panel)
#
# Only the `genome` row of the summary is used: with -r, methylsieve ran on that region's reads alone,
# without --control-contig, so the row covers exactly the region. Writes, for one sample:
# (<id> is methylsieve, or methylsieve_<kind>_<region> in lower case with anything but letters and digits as _)
#   <sample>.<id>_mqc.tsv        templates, CpG methylation, CpH and per-context conversion and the learned
#                                mask lengths (table)
#   <sample>.<id>_mbias_mqc.yaml CpG methylation per read cycle, one line per read end (line graph)

set -euo pipefail
export LC_ALL=C

usage() {
    echo "Usage: methylsieve_summary.sh [-r region] [-k panel|control] [--] <sample> <summary.tsv> <mbias.tsv>" >&2
    exit 2
}

region=""
kind=panel
while getopts "r:k:" opt; do
    case "$opt" in
        r) region=$OPTARG ;;
        k) kind=$OPTARG ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[ $# -eq 3 ] || usage
[[ $kind == panel || $kind == control ]] || { echo "methylsieve_summary.sh: -k must be panel or control, got '$kind'" >&2; exit 2; }

sample=$1
summary=$2
mbias=$3

if [ -n "$region" ]; then
    id="methylsieve_${kind}_$(printf '%s' "$region" | tr '[:upper:]' '[:lower:]' | sed 's/[^a-z0-9]/_/g')"
    title="methylsieve (${kind} ${region})"
    scope="reads overlapping the ${kind} ${region} (both mates of each pair)"
else
    id=methylsieve
    title=methylsieve
    scope="all reads except those on --control_contigs"
fi
# Titles and descriptions go into double-quoted YAML strings
title=${title//\\/\\\\}; title=${title//\"/\\\"}
scope=${scope//\\/\\\\}; scope=${scope//\"/\\\"}

awk -F '\t' -v OFS='\t' -v sample="$sample" -v id="$id" -v title="$title" -v scope="$scope" '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["scope"] == "genome" { for (k in col) row[k] = $col[k]; found = 1 }
    function header(key, name, desc, suffix, fmt, scale) {
        print "#     " key ":"
        print "#         title: \"" name "\""
        print "#         description: \"" desc "\""
        if (suffix) print "#         suffix: \"" suffix "\""
        print "#         format: \"" fmt "\""
        print "#         scale: \"" scale "\""
    }
    function pct(key) { return (row[key] == "" || row[key] == "NA") ? "" : sprintf("%.3f", 100 * row[key]) }
    END {
        if (!found) { print "methylsieve_summary.sh: no genome row in the summary" > "/dev/stderr"; exit 1 }
        print "# id: \"" id "\""
        print "# section_name: \"" title "\""
        print "# description: \"Conversion per context from methylsieve, over " scope ", after masking the read ends it learned to be biased (M-bias). For TAPS and 5-Base data, CpG conversion is the CpG methylation level and CpH conversion is background.\""
        print "# plot_type: \"table\""
        print "# pconfig:"
        print "#     id: \"" id "_table\""
        print "#     title: \"" title ": conversion\""
        print "# headers:"
        header("templates", "Templates", "Read pairs (or single reads) with at least one primary alignment that methylsieve evaluated", "", "{:,.0f}", "Greens")
        header("cpg_meth", "CpG meth", "CpG methylation: converted CpG sites over all CpG sites", "%", "{:,.2f}", "RdYlBu-rev")
        header("cph_conv", "CpH conv", "Conversion at CpA, CpC and CpT sites (background for TAPS and 5-Base)", "%", "{:,.3f}", "OrRd")
        header("cpa_conv", "CpA conv", "Conversion at CpA sites", "%", "{:,.3f}", "OrRd")
        header("cpc_conv", "CpC conv", "Conversion at CpC sites", "%", "{:,.3f}", "OrRd")
        header("cpt_conv", "CpT conv", "Conversion at CpT sites", "%", "{:,.3f}", "OrRd")
        header("r1_mask_5p", "R1 5p mask", "Read 1 cycles masked at the 5p end", "", "{:,.0f}", "Purples")
        header("r2_mask_5p", "R2 5p mask", "Read 2 cycles masked at the 5p end", "", "{:,.0f}", "Purples")
        header("se_mask_5p", "SE 5p mask", "Single-end read cycles masked at the 5p end", "", "{:,.0f}", "Purples")
        header("se_mask_3p", "SE 3p mask", "Single-end read cycles masked at the 3p end", "", "{:,.0f}", "Purples")
        print "Sample", "templates", "cpg_meth", "cph_conv", "cpa_conv", "cpc_conv", "cpt_conv", "r1_mask_5p", "r2_mask_5p", "se_mask_5p", "se_mask_3p"
        print sample, row["n_evaluated"], pct("CpG_meth_rate"), pct("CpH_conv_rate"), pct("CpA_conv_rate"), pct("CpC_conv_rate"), pct("CpT_conv_rate"), \
            row["r1_mask_5p"], row["r2_mask_5p"], row["se_mask_5p"], row["se_mask_3p"]
    }
' "$summary" > "${sample}.${id}_mqc.tsv"

# CpG methylation per cycle, as YAML: cycles without CpG sites are left out, which a TSV can't do
awk -F '\t' -v sample="$sample" -v id="$id" -v title="$title" -v scope="$scope" '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["context"] == "CpG" && $col["n_total"] > 0 {
        line = sample " " $col["read"] " " $col["end"]
        if (!(line in seen)) { seen[line] = 1; lines[++n_lines] = line }
        points[line] = points[line] sprintf("        %d: %.2f\n", $col["cycle"], 100 * $col["n_methylated"] / $col["n_total"])
    }
    END {
        if (!n_lines) exit
        out = sample "." id "_mbias_mqc.yaml"
        print "id: \"" id "_mbias\"" > out
        print "section_name: \"" title " M-bias\"" > out
        print "description: \"CpG methylation per read cycle from methylsieve, over " scope ", counted from the 5p end of each read (and from the 3p end for single-end reads). The learned masks cut off the cycles before the curve levels out.\"" > out
        print "plot_type: \"linegraph\"" > out
        print "pconfig:" > out
        print "    id: \"" id "_mbias_plot\"" > out
        print "    title: \"" title ": CpG M-bias\"" > out
        print "    xlab: \"Read cycle\"" > out
        print "    ylab: \"CpG methylation (%)\"" > out
        print "    ymin: 0" > out
        print "data:" > out
        for (i = 1; i <= n_lines; i++) {
            print "    \"" lines[i] "\":" > out
            printf "%s", points[lines[i]] > out
        }
    }
' "$mbias"
