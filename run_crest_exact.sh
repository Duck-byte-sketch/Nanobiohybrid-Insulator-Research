#!/bin/bash
set -euo pipefail

if [[ "${CONDA_DEFAULT_ENV:-}" != "mg_nanobio" ]]; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate mg_nanobio
fi

REPO_DIR="/mnt/c/Users/Student/Nanobiohybrid-Insulator-Research"
cd "$REPO_DIR"

TOTAL_CORES=$(nproc)
THREADS=$(( TOTAL_CORES > 4 ? TOTAL_CORES - 2 : TOTAL_CORES ))

ulimit -s unlimited
export OMP_STACKSIZE=8G
export OMP_NUM_THREADS=${THREADS}
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_MAX_ACTIVE_LEVELS=1

OUT_BASE="${REPO_DIR}/hc_work/crest_exact"
mkdir -p "$OUT_BASE"

run_crest() {
    local name="$1"
    local xyz_path="$2"
    local chrg="$3"
    local extra_flags="${4:-}"

    if [[ ! -f "$xyz_path" ]]; then
        echo "[SKIP] Missing $xyz_path"
        return
    fi

    local tmp_dir="/tmp/crest_${name}_$$"
    local dst_dir="${OUT_BASE}/${name}"
    if [[ -f "${dst_dir}/crest_best.xyz" ]]; then
        echo "[SKIP] ${name} already completed (${dst_dir}/crest_best.xyz)"
        return
    fi
    mkdir -p "$tmp_dir" "$dst_dir"
    cp "$xyz_path" "$tmp_dir/struc.xyz"

    echo "[$(date)] Starting CREST: ${name} (chrg=${chrg}, threads=${THREADS}, flags='${extra_flags}')"
    (
        cd "$tmp_dir"
        crest struc.xyz --gfn2 --alpb thf --chrg "${chrg}" \
            --ewin 10.0 --rthr 0.125 --ethr 0.05 --bthr 0.01 \
            -T "${THREADS}" ${extra_flags} > crest.log 2>&1
    )
    cp "$tmp_dir"/crest_best.xyz "$tmp_dir"/crest_conformers.xyz "$tmp_dir"/crest.log "$dst_dir/" 2>/dev/null || true
    rm -rf "$tmp_dir"
    echo "[$(date)] Finished CREST: ${name} -> ${dst_dir}/crest_best.xyz"
}

# 1. Free ligands & dication complexes from biohybrid_screen_v2
run_crest "free_Zwitterion_Bet"            "biohybrid_screen_v2/free_Zwitterion_Bet/xtbopt.xyz"            0
run_crest "complex_Mg_DME2_DME"            "biohybrid_screen_v2/complex_Mg_DME2_DME/xtbopt.xyz"            2
run_crest "complex_Mg_DME2_Zwitterion_Bet" "biohybrid_screen_v2/complex_Mg_DME2_Zwitterion_Bet/xtbopt.xyz" 2
run_crest "complex_Mg_DME2_Amide_DMA"      "biohybrid_screen_v2/complex_Mg_DME2_Amide_DMA/xtbopt.xyz"      2

# 2. Hopping endpoints from relaxed_hop_v2 (pure betaine vs. hybrid amide-betaine)
run_crest "hop_pure_bet_start"   "relaxed_hop_v2/pure_bet_fwd_0/xtbopt.xyz"    2 "--nci --noreftopo"
run_crest "hop_pure_bet_end"     "relaxed_hop_v2/pure_bet_fwd_14/xtbopt.xyz"   2 "--nci --noreftopo"
run_crest "hop_hybrid_dma_start" "relaxed_hop_v2/hybrid_dma_fwd_0/xtbopt.xyz"  2 "--nci --noreftopo"
run_crest "hop_hybrid_dma_end"   "relaxed_hop_v2/hybrid_dma_fwd_14/xtbopt.xyz" 2 "--nci --noreftopo"

# 3. Counterion (Cl-) Contact vs. Outer-Sphere Ensembles from lc_counterion.json
run_crest "counterion_Mg_DME3_Cl_0"         "lc_work/counterion/Mg_DME3_Cl_0/xtbopt.xyz"         1 "--nci --noreftopo"
run_crest "counterion_Mg_DME2_Betaine_Cl_1" "lc_work/counterion/Mg_DME2_Betaine_Cl_1/xtbopt.xyz" 1 "--nci --noreftopo"
run_crest "counterion_Mg_DME2_DMA_Cl_1"     "lc_work/counterion/Mg_DME2_DMA_Cl_1/xtbopt.xyz"     1 "--nci --noreftopo"
run_crest "counterion_Mg_DME2_MeOEt_Cl_2"   "lc_work/counterion/Mg_DME2_MeOEt_Cl_2/xtbopt.xyz"   1 "--nci --noreftopo"

echo "=== [$(date)] All exact CREST ensembles completed ==="
