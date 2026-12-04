#!/bin/bash
# rcut_run.sh SOURCE N RCUT_um [RCUT_um ...]
# R_cut convergence runs (docs/NEXT.md, night 2026-12-04) with examples/sapphire.
# SOURCE: A (1 keV, centre), B (3 keV, centre), C (1 keV, 5 um below the top
# electrode).  Same seed for every R_cut of a source, so the events start
# identically and only the Coulomb range differs.  Writes
# docs/verification/data/rcut/<SOURCE>_<RCUT>um_{tracks,events}.csv.
# Needs: SAPPHIRE_EXE (g4cmpSapphire), G4CMP_COMMIT, Geant4 and G4CMP env.
# RCUT_DIR (optional, default rcut): output folder under data/.
set -e
here=$(cd "$(dirname "$0")" && pwd)
out=$here/data/${RCUT_DIR:-rcut}
src=$1; n=$2; shift 2
case $src in
  A) E="1 keV"; pos="0 0 0 um";   seed=101 ;;
  B) E="3 keV"; pos="0 0 0 um";   seed=102 ;;
  C) E="1 keV"; pos="0 0 245 um"; seed=103 ;;
  *) echo "unknown source $src"; exit 1 ;;
esac
mkdir -p $out
for rc in "$@"; do
  tag=${src}_${rc}um
  mac=$out/$tag.mac
  cat > $mac <<MAC
/control/verbose 0
/run/verbose 0
/random/setSeeds $seed 1
/sapphire/output/prefix $out/$tag
/sapphire/output/steps false
/sapphire/output/tag $tag
/sapphire/maxTime 1.1 us
/run/initialize
/g4cmp/coulombCutoff $rc um
/g4cmp/polaronMaxTime 1 us
/sapphire/gunMode hit
/sapphire/hitEnergy $E
/sapphire/hitSigma 1 um
/gun/position $pos
/sapphire/fieldVcm 0 0 0
/run/beamOn $n
MAC
  t0=$(date +%s)
  $SAPPHIRE_EXE $mac > $out/$tag.log 2>&1
  echo "$tag N=$n exit $? wall $(( $(date +%s) - t0 )) s"
done
