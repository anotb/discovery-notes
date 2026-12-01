#include <cstdlib>
#include "quad_driver.hpp"
int main(int argc, char** argv) {
    const int width = argc > 1 ? std::atoi(argv[1]) : 1;
    return gquad::ComputeAndOutputPyramids3D({8}, gquad::SearchWidth{width});
}
