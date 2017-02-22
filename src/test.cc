#include <cassert>

#include "Process.hh"
#include "Utility.hh"

// Code to test if certain functions compiled appropriately and that the updates didn't break anything.
// Only used in the pushing to gitlab
int main() {
    double Li21 = 1.299714723004958;
    assert(fabs(xLi(2,0.9)-Li21)<1E-6);

    return 0;
}
