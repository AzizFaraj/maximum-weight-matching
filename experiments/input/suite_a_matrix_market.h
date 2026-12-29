#ifndef SUITE_A_MATRIX_MARKET_H
#define SUITE_A_MATRIX_MARKET_H

#include <algorithm>
#include <charconv>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#include "suite_b_matrix_market.h"

// Compatibility reader for the stored Suite A inputs only.  Its topology and
// duplicate-edge normalization match the successful historical Suite A loader.
// Unlike that loader's floating conversion, decimal weights are interpreted
// exactly: this reader never rounds, rescales, or generates stored weights.
// The strict Suite B reader remains a separate, unchanged entry point.
namespace SuiteAMatrixMarket {

using SuiteBMatrixMarket::InputEdge;
using SuiteBMatrixMarket::asciiSpace;
using SuiteBMatrixMarket::edgeLess;
using SuiteBMatrixMarket::lineError;
using SuiteBMatrixMarket::skipSpaces;

inline bool digit(char c) { return c >= '0' && c <= '9'; }

// The token is an unsigned mathematical integer expressed as an integer,
// decimal, or decimal exponent, optionally preceded by '+'.  A leading '-'
// (including negative zero) is rejected.  All arithmetic is integer arithmetic;
// LLONG_MAX is preserved even on platforms where long double is only double.
inline bool parseIntegralWeightToken(const char* begin, const char* end,
                                     long long* value) {
  if (begin == end) return false;
  if (*begin == '+') ++begin;
  if (begin == end || *begin == '-') return false;

  // The normal generated/stored integer spelling needs no string allocation.
  const auto fast = std::from_chars(begin, end, *value, 10);
  if (fast.ec == std::errc() && fast.ptr == end) return *value >= 0;

  const char* cursor = begin;
  std::string digits;
  std::size_t fractionalDigits = 0;
  bool haveDigits = false;
  while (cursor != end && digit(*cursor)) {
    haveDigits = true;
    digits.push_back(*cursor++);
  }
  if (cursor != end && *cursor == '.') {
    ++cursor;
    while (cursor != end && digit(*cursor)) {
      haveDigits = true;
      digits.push_back(*cursor++);
      ++fractionalDigits;
    }
  }
  if (!haveDigits) return false;

  std::uint64_t exponentMagnitude = 0;
  bool exponentNegative = false;
  bool exponentOverflow = false;
  if (cursor != end && (*cursor == 'e' || *cursor == 'E')) {
    ++cursor;
    if (cursor != end && (*cursor == '+' || *cursor == '-')) {
      exponentNegative = *cursor == '-';
      ++cursor;
    }
    if (cursor == end || !digit(*cursor)) return false;
    while (cursor != end && digit(*cursor)) {
      const unsigned int d = static_cast<unsigned int>(*cursor++ - '0');
      if (!exponentOverflow) {
        if (exponentMagnitude >
            (std::numeric_limits<std::uint64_t>::max() - d) / 10) {
          exponentOverflow = true;
        } else {
          exponentMagnitude = exponentMagnitude * 10 + d;
        }
      }
    }
  }
  if (cursor != end) return false;

  const std::size_t first = digits.find_first_not_of('0');
  if (first == std::string::npos) {
    *value = 0;
    return true;  // Zero remains zero even with an arbitrarily long exponent.
  }
  if (exponentOverflow) return false;

  std::size_t last = digits.size();
  std::uint64_t appendZeros = 0;
  std::uint64_t removeDigits = 0;
  if (exponentNegative) {
    // A nonzero value cannot lose more digits than it has.  This bound also
    // avoids overflowing fractionalDigits + exponentMagnitude.
    if (exponentMagnitude > last ||
        fractionalDigits > last - exponentMagnitude) return false;
    removeDigits = fractionalDigits + exponentMagnitude;
  } else if (exponentMagnitude >= fractionalDigits) {
    appendZeros = exponentMagnitude - fractionalDigits;
  } else {
    removeDigits = fractionalDigits - exponentMagnitude;
  }
  if (removeDigits > last - first) return false;
  for (std::uint64_t i = 0; i < removeDigits; ++i) {
    if (digits[last - 1 - static_cast<std::size_t>(i)] != '0') return false;
  }
  last -= static_cast<std::size_t>(removeDigits);
  const std::size_t significantDigits = last - first;
  if (significantDigits == 0 || significantDigits > 19 ||
      appendZeros > 19 - significantDigits) return false;

  long long result = 0;
  const long long maximum = std::numeric_limits<long long>::max();
  for (std::size_t i = first; i < last; ++i) {
    const int d = digits[i] - '0';
    if (result > (maximum - d) / 10) return false;
    result = result * 10 + d;
  }
  for (std::uint64_t i = 0; i < appendZeros; ++i) {
    if (result > maximum / 10) return false;
    result *= 10;
  }
  *value = result;
  return true;
}

inline bool ignorableLine(const std::string& line) {
  const char* cursor = line.data();
  const char* end = cursor + line.size();
  skipSpaces(&cursor, end);
  return cursor == end || *cursor == '%';
}

inline std::string lowerAscii(std::string token) {
  for (char& c : token) if (c >= 'A' && c <= 'Z') c += 'a' - 'A';
  return token;
}

inline bool parseBanner(const std::string& line) {
  const char* cursor = line.data();
  const char* end = cursor + line.size();
  std::vector<std::string> tokens;
  while (true) {
    skipSpaces(&cursor, end);
    if (cursor == end) break;
    const char* start = cursor;
    while (cursor != end && !asciiSpace(*cursor)) ++cursor;
    tokens.push_back(lowerAscii(std::string(start, cursor)));
    if (tokens.size() > 5) return false;
  }
  return tokens.size() == 5 && tokens[0] == "%%matrixmarket" &&
         tokens[1] == "matrix" && tokens[2] == "coordinate" &&
         (tokens[3] == "pattern" || tokens[3] == "integer" ||
          tokens[3] == "real") &&
         (tokens[4] == "general" || tokens[4] == "symmetric");
}

inline bool parseCoordinate(const std::string& line, std::uint64_t* row,
                            std::uint64_t* col, long long* weight) {
  const char* cursor = line.data();
  const char* end = cursor + line.size();
  if (!SuiteBMatrixMarket::parseUnsignedToken(&cursor, end, row) ||
      !SuiteBMatrixMarket::parseUnsignedToken(&cursor, end, col)) return false;
  skipSpaces(&cursor, end);
  if (cursor == end) {
    *weight = 1;  // Historical Suite A's implicit value for a two-field record.
    return true;
  }
  const char* start = cursor;
  while (cursor != end && !asciiSpace(*cursor)) ++cursor;
  if (!parseIntegralWeightToken(start, cursor, weight)) return false;
  skipSpaces(&cursor, end);
  return cursor == end;
}

inline bool readMatrixMarket(const char* path, const std::string& graphKind,
                             std::size_t* n, std::vector<InputEdge>* edges,
                             std::string* error) {
  if (graphKind != "general" && graphKind != "bipartite") {
    *error = "unsupported graph kind: " + graphKind;
    return false;
  }
  errno = 0;
  std::ifstream file(path, std::ios::binary);
  if (!file) {
    *error = std::string("cannot open graph") +
             (errno ? std::string(": ") + std::strerror(errno) : "");
    return false;
  }
  std::size_t lineNumber = 1;
  try {
    std::string line;
    if (!std::getline(file, line)) {
      return lineError(path, lineNumber, "missing Matrix Market banner", error);
    }
    if (!parseBanner(line)) {
      return lineError(path, lineNumber,
                       "expected a coordinate pattern/integer/real Matrix Market "
                       "banner with general/symmetric storage", error);
    }
    std::uint64_t rows64 = 0, cols64 = 0, announced64 = 0;
    bool haveDimensions = false;
    while (std::getline(file, line)) {
      ++lineNumber;
      if (ignorableLine(line)) continue;
      if (!SuiteBMatrixMarket::parseDimensions(
              line, &rows64, &cols64, &announced64)) {
        return lineError(path, lineNumber,
                         "expected exactly three unsigned integers: rows cols nnz",
                         error);
      }
      haveDimensions = true;
      break;
    }
    if (!haveDimensions) {
      return lineError(path, lineNumber + 1,
                       file.bad() ? "I/O error reading dimensions" :
                                    "missing Matrix Market dimensions", error);
    }
    const std::uint64_t sizeMax = static_cast<std::uint64_t>(
        std::numeric_limits<std::size_t>::max());
    if (rows64 == 0 || cols64 == 0 || rows64 > sizeMax || cols64 > sizeMax) {
      return lineError(path, lineNumber,
                       "matrix dimensions must be positive and fit size_t", error);
    }
    if (graphKind == "general" && rows64 != cols64) {
      return lineError(path, lineNumber,
                       "general graph Matrix Market input must be square", error);
    }
    if (graphKind == "bipartite" && rows64 > sizeMax - cols64) {
      return lineError(path, lineNumber,
                       "bipartite row+column vertex count overflows size_t", error);
    }
    if (announced64 > sizeMax) {
      return lineError(path, lineNumber, "declared nnz does not fit size_t", error);
    }
    const std::size_t rows = static_cast<std::size_t>(rows64);
    const std::size_t cols = static_cast<std::size_t>(cols64);
    std::vector<InputEdge> parsedEdges;
    if (announced64 > parsedEdges.max_size()) {
      return lineError(path, lineNumber,
                       "declared nnz exceeds the edge container limit", error);
    }
    parsedEdges.reserve(static_cast<std::size_t>(announced64));
    std::uint64_t rawEntries = 0;
    while (std::getline(file, line)) {
      ++lineNumber;
      if (ignorableLine(line)) continue;
      std::uint64_t row64 = 0, col64 = 0;
      long long weight = 0;
      if (!parseCoordinate(line, &row64, &col64, &weight)) {
        return lineError(path, lineNumber,
                         "expected row column [nonnegative exactly integral weight]",
                         error);
      }
      if (rawEntries == announced64) {
        return lineError(path, lineNumber,
                         "coordinate record exceeds declared nnz=" +
                             std::to_string(announced64), error);
      }
      ++rawEntries;
      if (row64 == 0 || col64 == 0 || row64 > rows64 || col64 > cols64) {
        return lineError(path, lineNumber,
                         "edge endpoint is outside the declared dimensions", error);
      }
      std::size_t u = static_cast<std::size_t>(row64 - 1);
      std::size_t v = static_cast<std::size_t>(col64 - 1);
      if (graphKind == "bipartite") {
        v += rows;
      } else if (u == v) {
        continue;
      }
      if (u > v) std::swap(u, v);
      parsedEdges.push_back(InputEdge{u, v, weight});
    }
    if (file.bad()) {
      return lineError(path, lineNumber + 1,
                       "I/O error while reading coordinate records", error);
    }
    if (rawEntries != announced64) {
      return lineError(path, lineNumber + 1,
                       "unexpected EOF: declared nnz=" +
                           std::to_string(announced64) + " but read " +
                           std::to_string(rawEntries) + " coordinate records",
                       error);
    }
    std::sort(parsedEdges.begin(), parsedEdges.end(), edgeLess);
    std::size_t out = 0;
    for (std::size_t i = 0; i < parsedEdges.size(); ++i) {
      if (out && parsedEdges[out - 1].u == parsedEdges[i].u &&
          parsedEdges[out - 1].v == parsedEdges[i].v) {
        parsedEdges[out - 1].weight = std::max(
            parsedEdges[out - 1].weight, parsedEdges[i].weight);
      } else {
        parsedEdges[out++] = parsedEdges[i];
      }
    }
    parsedEdges.resize(out);
    *n = graphKind == "general" ? rows : rows + cols;
    edges->swap(parsedEdges);
    error->clear();
    return true;
  } catch (const std::bad_alloc&) {
    return lineError(path, lineNumber,
                     "insufficient memory while loading declared graph", error);
  } catch (const std::length_error&) {
    return lineError(path, lineNumber,
                     "input record or edge container exceeds implementation limit",
                     error);
  }
}

}  // namespace SuiteAMatrixMarket

#endif  // SUITE_A_MATRIX_MARKET_H
