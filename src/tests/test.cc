#include <cassert>

#include "../Process.hh"
#include "../Utility.hh"

// Code to test if certain functions compiled appropriately and that the updates didn't break anything.
// Only used in the pushing to gitlab
int main() {
    double Li21 = M_PI*M_PI/6;
    assert(fabs(xLi(2,1)-Li21)<1E-6);

    return 0;
}
