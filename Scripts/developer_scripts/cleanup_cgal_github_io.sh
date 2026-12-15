#!/usr/bin/env bash

set -euo pipefail
shopt -s nullglob

for directory in */; do
  pr=${directory%/}
  [[ "$pr" == "main" ]] && continue
  [[ "$pr" =~ ^[0-9]+$ ]] || continue

  state=$(GH_REPO=CGAL/cgal gh pr view "$pr" --json state --jq .state)
  printf '#%s: %s\n' "$pr" "$state"
  if [[ "$state" != "OPEN" ]]; then
    printf '%s\n' "-> Deleting ./$pr/"
    git rm -rf --quiet -- "./$pr"
    sed -i "\@https://cgal.github.io/${pr}/@d" index.html
  fi
done

directories=(*/)
if ((${#directories[@]} > 0)); then
  if grep -F -f <(printf '%s\n' "${directories[@]}") index.html > index-new.html; then
    mv index-new.html index.html
  else
    rm -f index-new.html
  fi
fi
