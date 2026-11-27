#!/bin/bash
# Local patch (KNU, 2026-11-25): stage-out helper.
#   sknano_stageout.sh LOCAL FINAL
# Copies LOCAL to FINAL. A FINAL under SKNANO_STAGEOUT_PREFIX (default
# /pnfs/knu.ac.kr/data/cms/) is written over xrootd (SKNANO_STAGEOUT_URL, default
# root://cluster142.knu.ac.kr/) with the adler32 checksum compared between source
# and destination and --posc (2026-11-26: an interrupted copy leaves no partial
# file; tested on dCache). Nothing on /pnfs is overwritten: an existing FINAL with
# the same size and adler32 as LOCAL is taken as already copied (a restarted job),
# otherwise the copy fails. Other destinations get a cp.
# 2026-11-27 (user): up to 3 copy attempts; after a failed xrdcp, a FINAL with the size
# and adler32 of LOCAL counts as copied (xrdcp can fail after the transfer completed).
# The result is checked over xrootd (size; NFS-mount metadata can lag behind), and
# every failure is logged with its step.
set -u
src=$1; dst=$2
prefix=${SKNANO_STAGEOUT_PREFIX:-/pnfs/knu.ac.kr/data/cms/}
url=${SKNANO_STAGEOUT_URL:-root://cluster142.knu.ac.kr/}
[[ -f "$src" ]] || { echo "stageout: no source $src" >&2; exit 1; }
if [[ "$dst" != "$prefix"* ]]; then
    mkdir -p "$(dirname "$dst")" && cp "$src" "$dst"
    exit $?
fi
rel=/${dst#"$prefix"}
size=$(stat -c %s "$src")
remote_size() { xrdfs "$url" stat "$rel" 2>/dev/null | awk '/^Size:/{print $2}'; }
same_file() {  # FINAL exists with the size and adler32 of LOCAL
    [[ "$(remote_size)" == "$size" ]] || return 1
    local a b
    a=$(xrdadler32 "$src" 2>/dev/null | awk '{print $1}')
    b=$(xrdfs "$url" query checksum "$rel" 2>/dev/null | awk '{print $2}')
    [[ -n "$a" && "$a" == "$b" ]]
}
s=$(remote_size)
if [[ -n "$s" ]]; then
    if same_file; then
        echo "stageout: $dst already present (same size and adler32)"
        exit 0
    fi
    echo "stageout: $dst exists (size $s, source $size) with other content; not overwritten" >&2
    exit 1
fi
for attempt in 1 2 3; do
    if xrdcp --nopbar --posc --path --cksum adler32:source "$src" "$url$rel"; then
        [[ "$(remote_size)" == "$size" ]] && { echo "stageout: $dst"; exit 0; }
        echo "stageout: attempt $attempt: xrdcp ok but size over xrootd is '$(remote_size)', source $size" >&2
    else
        echo "stageout: attempt $attempt: xrdcp failed for $dst" >&2
        if same_file; then echo "stageout: $dst complete after the failed xrdcp (same size and adler32)"; exit 0; fi
        [[ -n "$(remote_size)" ]] && { echo "stageout: $dst left with size $(remote_size); not overwritten" >&2; exit 1; }
    fi
    sleep $((attempt * 20))
done
echo "stageout: $dst not copied after 3 attempts" >&2
exit 1
