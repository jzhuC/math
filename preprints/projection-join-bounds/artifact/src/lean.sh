#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
for src in formal/*.lean; do
  printf '%s\n' "$src"
  log=$(lean "$src")
  printf '%s\n' "$log"
  if grep -Eq '(sorryAx|sorry|admit)' <<<"$log";then
    echo "unexpected placeholder"; exit 1
  fi
done
