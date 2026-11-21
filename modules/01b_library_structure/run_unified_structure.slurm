#!/usr/bin/env bash
#SBATCH --job-name=mirna_structure_v2
#SBATCH --partition=Low
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=modules/01b_library_structure/logs/unified_structure.%j.out
#SBATCH --error=modules/01b_library_structure/logs/unified_structure.%j.err
set -euo pipefail
export PATH=/opt/gridview/slurm/bin:/usr/bin:/bin:$PATH
R="${SLURM_SUBMIT_DIR:?submit from candidate root}"
cd "$R"
M="$R/modules/01b_library_structure"
python3.8 - "$R" <<'PY'
import sys,json
from pathlib import Path
r=Path(sys.argv[1]);c=json.loads((r/'config/mainline.json').read_text())
assert c['version']==r.name and c['status']=='release_candidate' and c['tree']==str(r)
assert (r.parents[1]/'current').resolve()!=r
assert c['do_not_start']==['12_report']
PY
set -a
source "$R/config/project.env"
set +a
source "$R/scripts/mirna_env.sh"
INDEX="$M/results_degradome_survey/bowtie_index/bowtie_transcripts"
# Index reused read-only from 77740, built against same pinned transcript FASTA.
export PYTHONDONTWRITEBYTECODE=1
mirna_env mirna-degradome python3 "$M/lib/unified_structure.py" \
 --config "$M/config/structure_survey.json" \
 --rules "$M/docs/unified_structure/rules.json" \
 --lock "$M/docs/unified_structure/preregistration_lock_r2.json" \
 --index "$INDEX" --threads "${SLURM_CPUS_PER_TASK:-8}" \
 --outdir "$M/results_unified_structure"
