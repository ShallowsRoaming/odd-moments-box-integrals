#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" != quick && "${1:-}" != "" ]]; then
    echo 'Usage: bash verify.sh [quick]' >&2; exit 2
fi
python anc/odd_moments_closed.py --test
python anc/odd_moments.py --test
python anc/compare_branch_tables.py
python anc/odd_moments_finite.py 6 1
python anc/odd_moments_finite.py 7 1
python anc/odd_moments_finite.py 7 3 --dps 90
if [[ "${1:-}" == quick ]]; then exit 0; fi
python anc/review/check_coefficients.py
python anc/review/check_low_weight.py .
python anc/review/check_degeneracies.py .
python anc/review/check_final_structure.py .
(
 cd anc
 python box67_generic_check.py
 python box67_reference.py
 python box6_finite.py
 python box6_algebraic_certificate.py
 python box6_root_certificate.py
 python box6_log_certificate.py
 python box6_polylog_certificate.py
 cd box7_certificate
 python box7_fixed_value.py
 python box7_algebraic_certificate.py
 python box7_root_certificate.py
 python box7_log_certificate.py
 python box7_polylog_certificate.py
)
