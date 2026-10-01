#include "io.hpp"
#include "kernel.hpp"
#include "red.hpp"
#include "theorem.hpp"

#include <filesystem>
#include <iostream>

int main(int argc, char** argv) {
    using namespace hexproof;
    try {
        require(argc == 2, "usage: proof_replay <theorem file>");
        const fs::path theorem_path = fs::absolute(argv[1]).lexically_normal();
        const fs::path directory = theorem_path.parent_path();
        const Theorem theorem = parse_theorem(read_text_file(theorem_path));

        verify_red_separation(theorem.coloring);
        Reader blue = Reader::open(blue_path(directory, theorem));
        Kernel kernel(blue, theorem.coloring, theorem.length);
        kernel.verify_blue();

        std::cout << "VERIFIED:\n"
                  << "  no red unit-distance pair\n"
                  << "  no blue L_" << theorem.length.get_str() << "\n"
                  << "  proof nodes checked: " << kernel.nodes_seen() << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECTED: " << error.what() << '\n';
        return 1;
    }
}
