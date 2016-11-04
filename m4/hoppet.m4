# AC_HOPPET([MINUMUM-VERSION, [ACTION-IF-FOUND, [ACTION-IF-NOT-FOUND]]])

    AC_DEFUN([AC_HOPPET],[
            AC_PATH_PROG(HOPPETCONFIG, hoppet-config, no, $PATH)
            if test ! x"$HOPPETCONFIG" = "xno"; then
            HOPPET_CXXFLAGS=`$HOPPETCONFIG --cxxflags`
            HOPPET_LDFLAGS=`$HOPPETCONFIG --ldflags`
            else 
            AC_MSG_ERROR([HOPPET cannot be found! Please make sure it is in the path])
            exit -1
            fi
            AC_SUBST(HOPPET_CPPFLAGS)
AC_SUBST(HOPPET_LDFLAGS)
    ])
