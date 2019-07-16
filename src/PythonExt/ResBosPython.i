%module pyResbos

%{
    #include "ResBos/PyResBos.hh"
    using namespace ResBos;
%}

%include "std_map.i"
%include "std_string.i"

%include "ResBos/PyResBos.hh"
