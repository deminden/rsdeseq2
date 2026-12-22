#!/bin/sh
# Install CRAN's R 4.6.2 on a hosted Intel macOS runner.
#
# The setup-r action also installs qpdf with Homebrew, which has no prebuilt
# qpdf for Intel macOS and builds it from source for over an hour. The checks
# here only need base R, so take CRAN's signed package, pinned by checksum.
set -eu
version=4.6.2
sha256=aa9b1dba09cc69710571ad93efba26a9bcb5a0098543dadc4bb8e419a423195e
url="https://cloud.r-project.org/bin/macosx/big-sur-x86_64/base/R-${version}-x86_64.pkg"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
curl --proto '=https' --fail --location --silent --show-error --retry 5 --output "$work/R.pkg" "$url"
echo "$sha256  $work/R.pkg" | shasum -a 256 --check
sudo installer -pkg "$work/R.pkg" -target /
/usr/local/bin/Rscript --vanilla -e "stopifnot(as.character(getRversion()) == '$version'); cat(R.version.string, R.version\$platform, '\n')"
