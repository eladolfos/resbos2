#ifndef ERROR_H
#define ERROR_H

#include <iostream>

enum errorList { cmdLineError, fileError, gridError, processError, alphasError, fxError, cflagError, sudError, procError, convError, resumError, pertError};

void error(std::string err, errorList errnum);

#endif
