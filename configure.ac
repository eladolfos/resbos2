#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.63])
AC_INIT(ResBos, 2.0, isaacs21@msu.edu)
AM_INIT_AUTOMAKE(ResBos,2.0)
AC_OUTPUT(Makefile src/Makefile)
AC_CONFIG_SRCDIR([src/Error.cc])
AC_CONFIG_HEADERS([config.h])

# Checks for programs.
AC_PROG_CC
AC_PROG_CXX
AC_LANG([C++])
AX_CXX_COMPILE_STDCXX_11([ext], [mandatory])

# Checks for libraries.
# FIXME: Replace `main' with a function in `-lgfortran':
AC_CHECK_LIB([gfortran], [main])
AC_LHAPDF(6.0,,AC_MSG_ERROR(Requires LHAPDF-6))
ROOT_PATH(5.28/00, ,AC_MSG_ERROR(Requires ROOT))

# Checks for header files.
AC_CHECK_HEADERS([stdint.h])

# Checks for typedefs, structures, and compiler characteristics.
AC_HEADER_STDBOOL
AC_C_INLINE
AC_TYPE_SIZE_T
AC_TYPE_UINT64_T

# Checks for library functions.
AC_FUNC_ERROR_AT_LINE
AC_CHECK_FUNCS([memset pow sqrt])

AC_OUTPUT
