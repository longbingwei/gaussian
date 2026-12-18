#ifndef GAUSSCODE_HASH_H
#define GAUSSCODE_HASH_H

#include <string>

namespace gausscode {

// Lower-case hexadecimal SHA-256 (FIPS 180-4).
std::string sha256Hex(const std::string &data);

// SHA-256 of a file's bytes (throws std::runtime_error when unreadable).
std::string sha256File(const std::string &path);

} // namespace gausscode

#endif
