#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
name=horizon-illumination-holographic-bulk-reconstruction-ads-cft
export SOURCE_DATE_EPOCH=1798243200
# Keep the bundled Fontconfig parser on a compatible, project-local configuration.
export FONTCONFIG_SYSROOT="$PWD/.build/fcroot"
export FONTCONFIG_FILE=/etc/fonts/fonts.conf
mkdir -p "$FONTCONFIG_SYSROOT"/{etc/fonts,usr/share,var/cache/fontconfig}
if [[ ! -e "$FONTCONFIG_SYSROOT/usr/share/fonts" ]]; then
    ln -s /usr/share/fonts "$FONTCONFIG_SYSROOT/usr/share/fonts"
fi
cp fonts.conf "$FONTCONFIG_SYSROOT/etc/fonts/"
tectonic -C -Z deterministic-mode --keep-logs "$name.tex" 2>&1 | tee .build/tectonic.txt
mv "$name.log" .build/
if grep -Ei 'warning:|overfull|underfull|missing character|^!' .build/{tectonic.txt,"$name.log"}; then
    exit 1
fi
qpdf --check "$name.pdf"
pdfinfo "$name.pdf" | grep -E '^Pages:|^Title:|^Author:'
sha256sum "$name.pdf"
