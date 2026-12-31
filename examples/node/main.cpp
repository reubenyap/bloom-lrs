#include <bloom/application.h>
#include "../files.h"

#include <exception>
#include <iomanip>
#include <iostream>
#include <set>
#include <vector>

using namespace bloom::app;

int main(int argc, char** argv) try {
    const auto profile = demo::take_profile(argc, argv);
    const int count = (argc - 2) / 2;
    if (count < 1 || count > int(key_count(profile)) || argc % 2 != 0) {
        std::cerr << "Usage: bloom-node [--profile 512|4096] RING_FILE MESSAGE_FILE SIGNATURE_FILE [MESSAGE_FILE SIGNATURE_FILE ...]\n"
                  << "Expected 1 to " << key_count(profile) << " message/signature pairs\n";
        return 2;
    }
    const auto ring = demo::read_ring(argv[1], profile);
    std::set<VerifiedTag> seen;
    // Set iterators stay valid on insertion. Keep input order without copying tags.
    std::vector<std::set<VerifiedTag>::iterator> order;
    order.reserve(count);
    for (int i = 2; i < argc; i += 2) {
        const auto message = demo::read_file(argv[i], demo::max_message_bytes);
        const auto signature = demo::read_bounded(argv[i + 1], max_signature_bytes);
        const auto tag = signature ? ring.verify(message, *signature) : std::nullopt;
        if (!tag) {
            std::cerr << "Invalid signature at input " << i / 2 << '\n';
            return 1;
        }
        const auto [position, inserted] = seen.insert(*tag);
        if (!inserted) {
            std::cerr << "Duplicate tag at input " << i / 2 << '\n';
            return 1;
        }
        order.push_back(position);
    }

    // Publish nothing until every input has verified and all tags are distinct.
    std::cout << std::hex << std::setfill('0');
    for (auto tag : order) {
        for (auto byte : tag->bytes()) std::cout << std::setw(2) << unsigned(byte);
        std::cout << '\n';
    }
    return std::cout.flush() ? 0 : 2;
} catch (const std::exception& error) {
    std::cerr << "bloom-node: " << error.what() << '\n';
    return 2;
}
