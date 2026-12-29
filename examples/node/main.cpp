#include <bloom/application.h>
#include "../files.h"

#include <exception>
#include <iomanip>
#include <iostream>

using namespace bloom::app;

int main(int argc, char** argv) try {
    if (argc != 4) {
        std::cerr << "Usage: bloom-node RING_FILE MESSAGE_FILE SIGNATURE_FILE\n";
        return 2;
    }
    // The node selects its own ordered ring and message independently of the signature.
    const auto ring = PreparedRing::decode(demo::read_file(argv[1], ring_bytes));
    const auto message = demo::read_file(argv[2], demo::max_message_bytes);
    const auto signature = demo::read_bounded(argv[3], max_signature_bytes);
    const auto tag = signature ? ring.verify(message, *signature) : std::nullopt;
    if (!tag) {
        std::cerr << "Invalid signature\n";
        return 1;
    }

    std::cout << std::hex << std::setfill('0');
    for (auto byte : tag->bytes()) std::cout << std::setw(2) << unsigned(byte);
    std::cout << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "bloom-node: " << error.what() << '\n';
    return 2;
}
