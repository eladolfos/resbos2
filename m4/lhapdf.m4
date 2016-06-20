# AC_LHAPDF([MINUMUM-VERSION, [ACTION-IF-FOUND, [ACTION-IF-NOT-FOUND]]])

    AC_DEFUN([AC_LHAPDF],[
            AC_PATH_PROG(LHAPDFCONFIG, lhapdf-config, no, $PATH)
            if test ! x"$LHAPDFCONFIG" = "xno"; then
            LHAPDF_CPPFLAGS=`$LHAPDFCONFIG --cppflags`
            LHAPDF_CXXFLAGS=`$LHAPDFCONFIG --cxxflags`
            LHAPDF_LDFLAGS=`$LHAPDFCONFIG --ldflags`
            else 
            AC_MSG_ERROR([LHAPDF cannot be found! Please make sure it is in the path])
            exit -1
            fi
#            if test $1; then
#            AC_MSG_CHECKING(if LHAPDF version >= [$1])
#            vers=`$LHAPDFCONFIG --version | tr './' ' ' | awk 'BEGIN { FS = " "; } { printf "%d", ($''1 * 1000 + $''2) * 1000 + $''3;}'`
#            requ=`echo $1 | tr './' ' ' | awk 'BEGIN { FS = " "; } { printf "%d", ($''1 * 1000 + $''2) * 1000 + $''3;}'`
#            if test $vers -lt $requ ; then 
#            AC_MSG_RESULT(no)
#            else 
#            AC_MSG_RESULT(yes)
#            fi
            AC_SUBST(LHAPDF_CPPFLAGS)
AC_SUBST(LHAPDF_LDFLAGS)
    ])


