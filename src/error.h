#ifndef ERROR_H
#define ERROR_H

#include <cstdlib>
#include <iostream>

/*************************************************************
 *                       ERROR LIST                          *
 * 1 Too many input arguments to executable                  *
 * 2 File not found errors                                   *
 * 3 Non-existent process error                              *
 * 4 Corrupt grid file                                       *
 * 5 Invalid grid file                                       *
 * 6 Invalid output format                                   *
 ************************************************************/

inline void error(std::string err, int errnum) {
    std::cerr << err << std::endl;
    exit(errnum);
}

#endif
