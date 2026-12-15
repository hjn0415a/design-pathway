#!/usr/bin/env bash
set -euo pipefail
installer_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
apt-get update
apt-get install -y --no-install-recommends hmmer glpk-utils \
    cmake make g++ autoconf automake libtool flex bison patch zlib1g-dev
rm -rf /var/lib/apt/lists/*

# EPA-ng is not packaged by Ubuntu 24.04. Use its pinned release and the
# upstream Bioconda recipe's ARM compatibility fixes (without Conda).
curl -fL --retry 3 https://codeload.github.com/Pbdas/epa-ng/tar.gz/refs/tags/v0.3.8 -o /tmp/epa-ng.tar.gz
echo 'd1db23919f49cfad202b18623e5eb30c3d6cedcc1705b944221daea8131cbb74  /tmp/epa-ng.tar.gz' | sha256sum -c -
tar -xzf /tmp/epa-ng.tar.gz -C /tmp
pushd /tmp/epa-ng-0.3.8
patch -p1 < "$installer_dir/epa-ng-patches/cmake.patch"
cmake -S . -B build
patch -p1 < "$installer_dir/epa-ng-patches/genesis.patch"
patch -p1 < "$installer_dir/epa-ng-patches/pll_modules.patch"
cmake --build build -j2
install -m 0755 bin/epa-ng /usr/local/bin/epa-ng
popd
rm -rf /tmp/epa-ng-0.3.8 /tmp/epa-ng.tar.gz

# Ubuntu's package called gappa is an unrelated arithmetic proof tool.
# Build the phylogenetic gappa release required by PICRUSt2 instead.
curl -fL --retry 3 https://codeload.github.com/lczech/gappa/tar.gz/refs/tags/v0.9.0 -o /tmp/gappa.tar.gz
echo '6c3e64c6621d1a3ae2ab9f7a3af8d6d130f35e3b260ab659ebf6b60e8364d126  /tmp/gappa.tar.gz' | sha256sum -c -
tar -xzf /tmp/gappa.tar.gz -C /tmp
cmake -S /tmp/gappa-0.9.0 -B /tmp/gappa-0.9.0/build
cmake --build /tmp/gappa-0.9.0/build -j2
install -m 0755 /tmp/gappa-0.9.0/bin/gappa /usr/local/bin/gappa
gappa examine graft --help > /dev/null
rm -rf /tmp/gappa-0.9.0 /tmp/gappa.tar.gz

pip install --no-cache-dir -r /app/requirements_picrust2.txt
curl -fL --retry 3 https://codeload.github.com/picrust/picrust2/tar.gz/refs/tags/v2.6.2 -o /tmp/picrust2-2.6.2.tar.gz
echo 'cb0a04c08e3ba5405033d1e7adfdeb10eaf7bbed4146e5c7e8dfb54a71d2f127  /tmp/picrust2-2.6.2.tar.gz' | sha256sum -c -
pip install --no-cache-dir --no-deps /tmp/picrust2-2.6.2.tar.gz
# PICRUSt2 2.6.2 hard-codes 5000 queries in both domain placements and does
# not expose a pipeline chunk option. Use a smaller configurable batch.
picrust2_package_dir="$(python -c 'import pathlib, picrust2; print(pathlib.Path(picrust2.__file__).parent)')"
patch -d "$picrust2_package_dir" -p1 < "$installer_dir/picrust2-patches/placement-chunk-size.patch"
python "$installer_dir/install_picrust2_references.py"
rm /tmp/picrust2-2.6.2.tar.gz
Rscript -e "options(timeout=600); install.packages('castor', repos='https://p3m.dev/cran/__linux__/noble/latest', dependencies=NA); stopifnot(requireNamespace('castor', quietly=TRUE))"

# Check the full default pipeline's executables and Python imports at build time.
picrust2_pipeline.py --version
epa-ng --version
gappa --version
hmmalign -h > /dev/null
glpsol --version
python -c 'import biom, dendropy, ete3, h5py, joblib, scipy, typeguard'
