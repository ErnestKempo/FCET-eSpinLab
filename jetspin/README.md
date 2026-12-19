# JETSPIN (optional, not included)

`jetspin_ref.py` compares the Python model with the original JETSPIN v1.22
(M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi,
Comput. Phys. Commun. 197 (2015) 227–238). JETSPIN is a separate program under the
Open Software License 3.0 and is **not distributed with this repository**. Nothing else
in the repository needs it.

To use `jetspin_ref.py`, get JETSPIN from its authors and build it. The comparison in
`README.md` was made with commit `9d013c1` of https://github.com/nanojets/jetspin, unmodified.

## Linux / WSL (gfortran)
```
git clone https://github.com/nanojets/jetspin jetspin/izvorni_kod
cd jetspin/izvorni_kod && git checkout 9d013c1
cd source && cp ../build/Makefile . && make gfortran
mkdir -p ../../bin && cp main.x ../../bin/
```

## Windows
With MSYS2 and the package `mingw-w64-x86_64-gcc-fortran`, run the same commands in the
MSYS2 MinGW shell and copy the executable to `jetspin\bin\jetspin.exe`
(link with `-static` so that it runs without MSYS2).

`jetspin_ref.py` looks for `jetspin/bin/main.x` (Linux) or `jetspin/bin/jetspin.exe`
(Windows). An executable elsewhere can be given in the environment variable `JETSPIN_EXE`.
Both folders, `jetspin/izvorni_kod/` and `jetspin/bin/`, are listed in `.gitignore`.
