#include "error.hh"

void error(std::string err, errorList errnum) {
    std::cerr << err << std::endl;
    exit(errnum);
}
