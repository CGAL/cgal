#!/usr/bin/env bash

set -euo pipefail

readonly url='https://cgal.geometryfactory.com/~cgaltest/doxygen_1_17_0_patched/doxygen'
# Update this digest only after verifying a replacement binary.
readonly sha256='2e86bc93db4bfdbb4960294b8ac5055bcfbe3a322c564a20bf1772548335203a'

binary=$(mktemp)
trap 'rm -f "$binary"' EXIT

curl --fail --location --silent --show-error "$url" --output "$binary"
printf '%s  %s\n' "$sha256" "$binary" | sha256sum --check --status
sudo install -m 755 "$binary" /usr/bin/doxygen
