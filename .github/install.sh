#!/bin/bash

set -exo pipefail

sudo apt-get update
sudo apt-get install -y \
 libmpfr-dev \
 libtbb-dev \
 libmetis-dev \
 libssh-dev \
 libeigen3-dev \
 qtbase5-dev libqt5sql5-sqlite libqt5opengl5-dev qtscript5-dev libqt5websockets5-dev \
 libqt5svg5-dev qttools5-dev qttools5-dev-tools \
 libboost-dev libboost-serialization-dev libboost-iostreams-dev libboost-filesystem-dev libboost-filesystem-dev \
 libvtk9-dev libgdcm-tools libvtkgdcm-dev libunwind-dev \
 libinsighttoolkit5-dev \
 libceres-dev \
 libglpk-dev \
 libopencv-dev \
 zsh \
 qt6-base-dev qt6-declarative-dev libqt6svg6-dev qt6-websockets-dev

# Update CMake; verify the installer before executing it.
sudo apt purge --auto-remove cmake
CMAKE_VER=$(curl --fail --location --silent --show-error \
  https://cmake.org/files/LatestRelease/cmake-latest-files-v1.json |
  jq -er '.version.string | select(type == "string" and test("^[0-9]+\\.[0-9]+\\.[0-9]+$"))')
CMAKE_URL="https://cmake.org/files/v${CMAKE_VER%.*}"
CMAKE_INSTALLER="cmake-${CMAKE_VER}-linux-x86_64.sh"
CMAKE_SHA256=$(curl --fail --location --silent --show-error \
  "${CMAKE_URL}/cmake-${CMAKE_VER}-SHA-256.txt" |
  awk -v name="$CMAKE_INSTALLER" '$2 == name { print $1 }')
if ! [[ "$CMAKE_SHA256" =~ ^[0-9a-f]{64}$ ]]; then
  echo "ERROR: invalid or missing CMake installer checksum" >&2
  exit 1
fi
installer=$(mktemp)
trap 'rm -f "$installer"' EXIT
curl --fail --location --silent --show-error \
  "${CMAKE_URL}/${CMAKE_INSTALLER}" --output "$installer"
printf '%s  %s\n' "$CMAKE_SHA256" "$installer" | sha256sum --check
sudo sh "$installer" --skip-license --prefix=/usr/local
