#!/bin/sh
# Build the anonymised supplementary material for the double-blind review
# of the OpenFOAM Journal: library, tests, tutorials, data and the scripts
# of the paper, without author names, affiliations or repository URL.
#
#   ./make_supplementary.sh [git-ref]      (default: HEAD)
#
# Writes supplementary.zip in this directory. Only committed files of
# git-ref are included: commit before running.
cd "${0%/*}" || exit 1
set -e

ref=${1:-HEAD}
out=$(pwd)/supplementary.zip
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
dir=$tmp/roughWallFunctions-supplementary

# Paths to ship; AUTHORS.txt, .github, the manuscript sources, the notes
# and the third-party papers of paper/ are left out
mkdir -p "$dir"
git -C .. archive "$ref" \
    Allwmake Allwclean LICENSE.txt README.md \
    roughWallFunctions tests tutorials \
    paper/figures/make_figures.py paper/figures/make_sketches.py \
    paper/figures/plot_channel.py paper/studies \
    | tar -x -C "$dir"

# Copyright headers of the C++ and Python sources: holders and repository
grep -rlIE "Copyright \(C\) [0-9-]+ CNRS, UGA, Grenoble INP|SedFoam/wallFunctions" \
    "$dir" | while read -r f; do
    sed -i -E \
        -e 's/(Copyright \(C\) [0-9-]+) CNRS, UGA, Grenoble INP/\1 The authors/' \
        -e '/^# \(https:\/\/github\.com\/SedFoam\/wallFunctions\)\.$/d' \
        -e 's/^# This file is part of roughWallFunctions$/# This file is part of roughWallFunctions./' \
        "$f"
done

# README: badges and clone URL point to the repository
sed -i \
    -e '/github\.com\/SedFoam\/wallFunctions/d' \
    -e 's/Developed at \*\*LEGI\*\*, this/This/' \
    -e 's|git clone https://github.com/sedfoam/wallFunctions|# unpack supplementary.zip, then|' \
    -e 's|^cd wallFunctions$|cd roughWallFunctions-supplementary|' \
    "$dir/README.md"
# Developers section of the README (up to the next section)
awk '/^Developers$/ {skip = 1; next}
     skip && /^[A-Z].*/ && prev == "" {skip = 0}
     {prev = $0} !skip' "$dir/README.md" > "$tmp/README.md"
mv "$tmp/README.md" "$dir/README.md"

# Fail if anything identifying is left
pattern='bonamy|chauchat|renaud|mathieu|puig|chassagne|gilletta|kaczmarek|nagel|artelia|grenoble|gricad|sedfoam/wallFunctions|legi\.cnrs'
if grep -rnIiE "$pattern" "$dir" || grep -rnIwE "LEGI|Bertrand Olivier|Olivier Bertrand" "$dir"; then
    echo "Identifying information left in the archive (see above)" >&2
    exit 1
fi

rm -f "$out"
(cd "$tmp" && zip -qr "$out" roughWallFunctions-supplementary)
echo "Written $out"
