#!/bin/bash
# gesi_identity.sh REF_SRC REF_INSTALL NEW_SRC NEW_INSTALL OUTDIR
# Bit-identity check for germanium (DECISIONS: Ge/Si must stay bit-identical
# with the defaults).  Builds the upstream charge and phonon examples (both
# Ge) from each source tree against its own G4CMP install, runs the same
# macros with the same seeds, and compares the hit files byte for byte.
# Needs the Geant4 environment (geant4.sh) already sourced; GEANT4_DIR
# (default ~/Desktop/geant4Ins/lib/Geant4-10.7.4) for cmake.
# Si: no G4CMP example in the repository uses a Si lattice; not covered here.
set -e
[ $# -eq 5 ] || { echo "usage: $0 REF_SRC REF_INSTALL NEW_SRC NEW_INSTALL OUTDIR"; exit 1; }
G4DIR=${GEANT4_DIR:-$HOME/Desktop/geant4Ins/lib/Geant4-10.7.4}
OUT=$5
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

run() {
  src=$1; inst=$2; tag=$3
  d=$OUT/$tag
  mkdir -p "$d"
  (
    export G4CMPINSTALL=$inst/share/G4CMP
    source "$G4CMPINSTALL/g4cmp_env.sh"
    export DYLD_LIBRARY_PATH=$inst/lib:$DYLD_LIBRARY_PATH
    for ex in charge phonon; do
      mkdir -p "$d/build-$ex"
      (cd "$d/build-$ex" && cmake -DGeant4_DIR="$G4DIR" "$src/examples/$ex" > cmake.log 2>&1 \
         && make -j8 > make.log 2>&1) || { echo "$tag: build of $ex failed, see $d/build-$ex"; exit 1; }
    done
    cd "$d"
    printf '/random/setSeeds 4711 1\n/gun/number 20\n/run/initialize\n/run/beamOn 10\n' > charge.mac
    t0=$(date +%s); ./build-charge/g4cmpCharge charge.mac > charge.log 2>&1
    echo "$tag charge: exit $? wall $(( $(date +%s) - t0 )) s"
    printf '/random/setSeeds 4711 1\n/run/initialize\n/run/beamOn 5\n' > phonon.mac
    t0=$(date +%s); ./build-phonon/g4cmpPhonon phonon.mac > phonon.log 2>&1
    echo "$tag phonon: exit $? wall $(( $(date +%s) - t0 )) s"
  )
}

run "$1" "$2" ref
run "$3" "$4" new
for f in charge_hits.txt phonon_hits.csv; do
  a=$OUT/ref/$f; b=$OUT/new/$f
  if [ ! -s "$a" ] || [ ! -s "$b" ]; then echo "$f: MISSING or empty"; continue; fi
  if cmp -s "$a" "$b"; then echo "$f: IDENTICAL ($(wc -l < "$a") lines)"
  else echo "$f: DIFFERENT"; diff "$a" "$b" | head -5; fi
done
