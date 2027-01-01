#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base='https://raw.githubusercontent.com/gwosc-tutorial/LOSC_Event_tutorial/master'
for d in H L; do
    case "$d" in
      H) id=08810603179c861ab6c71bc79873915e46debab4 ;;
      L) id=b4e631eeec03459d029d4e3af643837148ac0947 ;;
    esac
    file="$tmp/$d.hdf5"
    curl -fsSL "$base/$d-${d}1_LOSC_4_V2-1126259446-32.hdf5" -o "$file"
    test "$(git hash-object "$file")" = "$id"
    h5dump -d /strain/Strain -b LE -o "$tmp/$d.bin" "$file" >/dev/null
done
python3 pilot.py "$tmp/H.bin" "$tmp/L.bin"
