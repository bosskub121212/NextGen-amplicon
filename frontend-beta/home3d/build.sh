#!/usr/bin/env bash
# Build ../home3d.js (the 3D Home page, three.js inside) from home3d.src.js. Needs node + network once (npm).
#   bash frontend-beta/home3d/build.sh
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
W="${HOME3D_WORK:-$HOME/.cache/ngamp-home3d}"
mkdir -p "$W"
cd "$W"
[[ -f package.json ]] || npm init -y >/dev/null
[[ -d node_modules/three ]] || npm install --silent three@0.170.0 esbuild@0.24.0
cp "$D/home3d.src.js" "$W/home3d.src.js"
npx esbuild home3d.src.js --bundle --minify --format=iife --legal-comments=none --banner:js="/* NextGen-Amplicon 3D Home. Includes three.js r170 (MIT License, Copyright 2010-2024 three.js authors, https://threejs.org) */" --outfile="$D/../home3d.js" --log-level=warning
echo "built $(du -h "$D/../home3d.js" | cut -f1) $D/../home3d.js"
