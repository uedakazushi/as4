#!/usr/bin/env bash
set -euo pipefail
research_root=$(git rev-parse --show-toplevel)
cd "$research_root"
if [ ! -d work/pml/.git ]; then git clone https://github.com/vneiger/pml.git work/pml; fi
git -C work/pml checkout f309c1d86117c4ef34729d14bd99d4c88619c7b1
curl -fsSL 'https://deb.debian.org/debian/pool/main/n/ntl/libntl-dev_11.5.1-1+b3_amd64.deb' -o work/libntl-dev.deb
sha256sum -c <<'EOF'
d817cf7f434e5b084652c8ac9f7a74ae74d14b5584c0a38f634cc24a053d2b68  work/libntl-dev.deb
EOF
dpkg-deb -x work/libntl-dev.deb work/ntl-dev-root
ln -sf /workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/libntl.so.44.0.1 work/ntl-dev-root/usr/lib/x86_64-linux-gnu/libntl.so
cd work/pml/ntl-extras
make -j4 CXXFLAGS="-Wall -std=c++11 -O3 -march=native -I../../include -I$research_root/work/ntl-dev-root/usr/include"
cd "$research_root"
g++ -std=c++11 -O3 -march=native -Iwork/pml/ntl-extras/include -Iwork/ntl-dev-root/usr/include work/3351_pml_kernel_client.cpp work/pml/ntl-extras/lib/*.o -Lwork/ntl-dev-root/usr/lib/x86_64-linux-gnu -Wl,-rpath-link,/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu -lntl -lgmp -lm -o work/3351_pml_kernel_client
