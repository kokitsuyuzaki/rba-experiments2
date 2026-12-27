#!/usr/bin/env bash
# 07 DoRothEA TFbenchmark data (Zenodo 2646279, 9.07 GB), resumable; verify md5
cd /data/rba2/raw/p07
until curl -sL --retry 10 -C - -o data.zip "https://zenodo.org/api/records/2646279/files/data.zip/content"; do sleep 30; done
echo "0e67257d8e4747cd195d0e8082ab0abe  data.zip" | md5sum -c - && touch DONE
