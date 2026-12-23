#!/usr/bin/env bash
# Install the apt packages of a CI job. Run this script as root: apt_install.sh <package>...
#
# A slow mirror keeps its connection open, so the timeouts of apt do not stop it. Each attempt to
# download therefore has a time limit. A normal download takes less than one minute. The next
# attempt keeps the files that are complete.
set -euo pipefail

# No job needs the Microsoft repository of the runner image, and its errors stop apt-get update.
rm -f /etc/apt/sources.list.d/microsoft-prod.*

for attempt in 1 2 3; do
    if timeout --kill-after=10s 3m bash -c \
        'apt-get update && apt-get install -y --no-install-recommends --download-only "$@"' bash "$@"; then
        # the packages are on the disk, so this command has no time limit
        apt-get install -y --no-install-recommends "$@"
        exit 0
    fi
    echo "::warning::Attempt $attempt to download the apt packages failed or reached its time limit."
    # The runner image lists the mirrors in the order of their priority. The next attempt uses the next mirror.
    if [[ -f /etc/apt/apt-mirrors.txt ]]; then
        sed -i '1{$!d}' /etc/apt/apt-mirrors.txt
    fi
    sleep 10
done

echo "::error::The apt packages are not available after 3 attempts."
exit 1
