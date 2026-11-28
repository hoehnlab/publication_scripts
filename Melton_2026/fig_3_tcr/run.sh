#!/usr/bin/env bash
# Figure 3 (spatial TCR repertoires of MG thymus and tonsil) and its supplementary panels.
#   bash fig_3_tcr/run.sh
# Figure 3 reads the TCR slot of the combined SIRUP objects that Figure 4 (step 02) builds. This script submits those
# steps first, with what they need from other folders. Use SKIP_PREREQ=1 if they are already built.
# Environment variables: see lib/common.sh.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
source "$ROOT/lib/steps.sh"
if [[ "$SKIP_PREREQ" != "1" ]]; then needs_spaceranger fig_3_tcr; needs_imgt fig_3_tcr; needs_processing fig_3_tcr; fi
finish_needs

prereq step_f4_objects
f3_fig=$(r f3_tcr "${ID[f4_objects]:-}" fig_3_tcr/subfigures/scripts/build_fig3_tcr.R)
emit_ids "$f3_fig"
