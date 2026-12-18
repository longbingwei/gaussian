#ifndef GAUSSCODE_HASH_H
#define GAUSSCODE_HASH_H

#include <string>

namespace gausscode {

// Lower-case hexadecimal SHA-256 (FIPS 180-4) of raw bytes; deterministic and
// independent of locale/endianness. Used for fixture, force and NN-table
// provenance in run records and manifests.
std::string sha256Hex(const std::string &data);

// SHA-256 of a file's bytes (throws std::runtime_error when unreadable).
// Binary mode preserves CRLF/LF bytes so hashes match file contents exactly.
std::string sha256File(const std::string &path);

} // namespace gausscode

#endif
