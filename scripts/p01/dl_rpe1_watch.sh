#!/usr/bin/env bash
cd /data/rba2/raw/p01/perturbase
while pgrep -f "static/RPE1_essential/" >/dev/null; do sleep 15; done
sz=$(stat -c %s RPE1_essential/RPE1_essential.raw.tar.gz)
[ "$sz" = "808399104" ] || curl -sL --retry 5 -C - -o RPE1_essential/RPE1_essential.raw.tar.gz "http://www.perturbase.cn/static/RPE1_essential/RPE1_essential.raw.tar.gz"
[ "$(stat -c %s RPE1_essential/RPE1_essential.raw.tar.gz)" = "808399104" ] && sha256sum RPE1_essential/RPE1_essential.raw.tar.gz > RPE1_essential/sha256.txt && touch RPE1_essential/DONE && echo "RPE1 ok"
