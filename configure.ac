# Process thie file with autoconf to produce a configure script
# autoreconf -i configure.ac -I /usr/local/aclocal.m4

AC_INIT(ResBos2, 2.0.0, isaacs21@msu.edu)
AM_INIT_AUTOMAKE(tar-ustar)
AC_PREFIX_DEFAULT(${PWD})
AC_CONFIG_MACRO_DIR([m4])

AC_CONFIG_SRCDIR([configure.ac])
AC_CONFIG_SRCDIR([src/main.cc])

# Check for compilers and python
AC_PROG_CXX
AC_PROG_CC
AM_PATH_PYTHON

# Libtool
# AC_PROG_LIBTOOL

# Check for ROOT
ROOT_PATH(5.28/00, DMYROOT="-DMYROOT", DMYROOT="")
AC_SUBST(DMYROOT)

# Check for LHAPDF first if given, then try to find on our own
AC_ARG_WITH([lhapdf], AS_HELP_STRING([--with-lhapdf],[indicate the position of the lhapdf-config file (should be located in the lhapdf/bin folder)]))
if test "x$with_lhapdf" != x; then
  LHAPDF="$with_lhapdf/lhapdf-config"
  echo "checking for lhapdf-config... $LHAPDF"
else
  AC_PATH_PROG(LHAPDF, lhapdf-config, no)
  AS_IF([test "x$LHAPDF" == xno], [AC_MSG_ERROR([Need LHAPDF Version 6 in order to run ResBos2])],[])
fi

# Define LHAPDF Variables
if test ! "x$LHAPDF" = "xno"; then
  LHAPDFLIBDIR=`$LHAPDF --libdir`
  LHAPDFINCDIR=`$LHAPDF --incdir`
  LHAPDFDATADIR=`$LHAPDF --datadir`
  LHAPDFCPPFLAGS=`$LHAPDF --cppflags`
  LHAPDFLDFLAGS=`$LHAPDF --ldflags`
  LHAPDFVERSION=`$LHAPDF --version`
  LHAPDFVERSIONMAJOR=`expr $LHAPDFVERSION : '\([[0-9]]*\)'`
  LHAPDFVERSIONMINOR=`expr $LHAPDFVERSION : '[[0-9]]*\.\([[0-9]]*\)'`
  LHAPDFVERSIONMICRO=`expr $LHAPDFVERSION : '[[0-9]]*\.[[0-9]]*\.\([[0-9]]*\)'`
  if test "x$LHAPDFVERSIONMICRO" ="x" ; then
      LHAPDFVERSIONMICRO="0"
  fi
  LHAPDFVERSION=`expr $LHAPDFVERSIONMAJOR \* 100 \+ $LHAPDFVESIONMINOR \* 10 \+ $LHAPDFVERSIONMICRO`
  AS_IF([test $LHAPDFVERSION < 600], [AC_MSG_ERROR([Need LHAPDF Version 6 in order to run ResBos2])],[])
fi

AC_SUBST(LHAPDFLIBDIR)
AC_SUBST(LHAPDFINCDIR)
AC_SUBST(LHAPDFDATADIR)
AC_SUBST(LHAPDFCPPFLAGS)
AC_SUBST(LHAPDFLDFLAGS)

# Check for cernlibs first if given, then try to find on our own
#AC_ARG_WITH([cernlib], AS_HELP_STRING([--with-cernlib],[indicate the position of your cernlibs used for compiling]))
#if test "x$with_cernlib" != x; then
#  CERN="$with_cernlib"
#  echo "checking for cernlib... $CERNLIB"
#  CERNLIB="-L$CERN -lpacklib"
#else
#  AC_PATH_PROG(CERN, cernlib, no)
#  AS_IF([test "x$CERN" == xno], [AC_MSG_ERROR([Need cernlibs to compile ResBos])],[])
#  CERNLIB=`$CERN packlib`
#fi

#AC_SUBST(CERNLIB)

# Check for pdfLaTeX
AC_CHECK_PROG(PDFLATEX, pdflatex, pdflatex)
AS_IF([test "x$PDFLATEX" != xpdflatex], [AC_MSG_WARN([Unable to create PDF version of the user manual.])],[])

AM_CONDITIONAL([HAVE_PDFLATEX], test -n "$PDFLATEX")

AC_CONFIG_FILES(Makefile src/Makefile)
AC_OUTPUT
AC_PROG_MAKE_SET
