#include <bloom/lrs.h>

int main() {
    return bloom::make_params(1, 1, true).N() == 512 ? 0 : 1;
}
