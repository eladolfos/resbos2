#include "Log.hh"

namespace LOGGER{
void* write_log(void *out) {
    logger* s = (logger*) out;
    while(s->outLog());
}
}
