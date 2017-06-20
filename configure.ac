#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.63])
AC_INIT(ResBos, 2.0, isaacs21@msu.edu)
AM_INIT_AUTOMAKE(ResBos,2.0)
AC_OUTPUT(Makefile src/Makefile)
AC_CONFIG_SRCDIR([src/ResBos2.cc])
AC_CONFIG_HEADERS([config.h])
AC_PREFIX_DEFAULT(`pwd`)

# Checks for programs.
AC_PROG_CC
AC_PROG_CXX
AC_LANG([C++])
AX_CXX_COMPILE_STDCXX_11([ext], [mandatory])
AC_PROG_LIBTOOL

AC_PROG_FC
AC_FC_LIBRARY_LDFLAGS
AC_FC_WRAPPERS
F77=$FC
AM_FFLAGS+$AM_FCFLAGS
FFLAGS="$FFLAGS $FCFLAGS"
AC_SUBST(FCFLAGS)
AC_SUBST(FFLAGS)
AC_SUBST(F77)
AC_SUBST(AM_FFLAGS)

# Checks for libraries.
# FIXME: Replace `main' with a function in `-lgfortran':
AC_CHECK_LIB([gfortran], [main])
AC_LHAPDF(6.0,,AC_MSG_ERROR(Requires LHAPDF-6))
ROOT_PATH(5.28/00, ,AC_MSG_ERROR(Requires ROOT))
`cd src && $ROOTCINT -f ParticleDict.cc -c -p Particle.hh linkdef.h && cd ..`
AC_HOPPET(1.2.0,,AC_MSG_ERROR(Requires HOPPET-1.2.0))
AC_CHECK_LIB(profiler,main)
AC_CHECK_LIB(tcmalloc,main)

# Checks for header files.
AC_CHECK_HEADERS([stdint.h,sys/stat.h,sys/types.h,unistd.h])

# Checks for typedefs, structures, and compiler characteristics.
AC_HEADER_STDBOOL
AC_C_INLINE
AC_TYPE_SIZE_T
AC_TYPE_UINT64_T

# Checks for library functions.
AC_FUNC_ERROR_AT_LINE
AC_CHECK_FUNCS([memset pow sqrt])

AC_OUTPUT
