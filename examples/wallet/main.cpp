// Demo only. The two test wallets store unencrypted keys on disk.
#include <bloom/application.h>
#include "../files.h"

#include <charconv>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

#include <sys/stat.h>

using namespace bloom::app;
namespace fs = std::filesystem;

struct Backup {
    Bytes bytes;
    ~Backup() { clear_secret(bytes); }
};

static SigningKey read_key(const char* path) {
    auto file = demo::open_input(path);
    std::setbuf(file.get(), nullptr);
    Backup backup{Bytes(wallet_size + 1)}; // Detect trailing data, even on a stream.
    auto& bytes = backup.bytes;
    const auto count = std::fread(bytes.data(), 1, bytes.size(), file.get());
    if (std::ferror(file.get())) throw std::runtime_error("Cannot read wallet backup");
    return SigningKey::restore(std::span(bytes).first(count));
}

static void write_new(const fs::path& path, const Bytes& bytes) {
    // Exclusive creation, even if a previous demo already wrote this path.
    auto* file = std::fopen(path.c_str(), "wbx");
    if (!file) throw std::runtime_error("Cannot create new file " + path.string());
    std::setbuf(file, nullptr);
    const auto written = std::fwrite(bytes.data(), 1, bytes.size(), file);
    if (std::fclose(file) != 0 || written != bytes.size()) {
        std::remove(path.c_str());
        throw std::runtime_error("Cannot write " + path.string());
    }
}

static void init(const fs::path& directory, Profile profile) {
    if (::mkdir(directory.c_str(), 0700) != 0)
        throw std::runtime_error("Cannot create new directory " + directory.string());

    std::vector<PublicKey> keys;
    const auto count = key_count(profile);
    keys.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto key = SigningKey::generate();
        keys.push_back(key.public_key());
        if (i < 2) {
            Backup backup{key.backup()};
            write_new(directory / (i == 0 ? "alice.key" : "bob.key"), backup.bytes);
        }
    }
    write_new(directory / "ring.bin", PreparedRing::from_keys(keys, profile).encode());
}

static std::size_t parse_index(std::string_view text, Profile profile) {
    std::size_t index;
    const auto end = text.data() + text.size();
    const auto [pos, error] = std::from_chars(text.data(), end, index);
    if (error != std::errc{} || pos != end || index >= key_count(profile))
        throw std::invalid_argument("Invalid ring index");
    return index;
}

int main(int argc, char** argv) try {
    ::umask(0077);
    const auto profile = demo::take_profile(argc, argv);
    if (argc == 3 && std::string_view(argv[1]) == "init") {
        init(argv[2], profile);
    } else if (argc == 7 && std::string_view(argv[1]) == "sign") {
        const auto index = parse_index(argv[4], profile);
        const auto key = read_key(argv[2]);
        const auto ring = demo::read_ring(argv[3], profile);
        const auto message = demo::read_file(argv[5], demo::max_message_bytes);
        write_new(argv[6], ring.sign(index, key, message));
    } else {
        std::cerr << "Usage: bloom-wallet [--profile 512|4096] init NEW_DIRECTORY\n"
                     "       bloom-wallet [--profile 512|4096] sign KEY_FILE RING_FILE INDEX MESSAGE_FILE NEW_SIGNATURE_FILE\n";
        return 2;
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << "bloom-wallet: " << error.what() << '\n';
    return 2;
}
