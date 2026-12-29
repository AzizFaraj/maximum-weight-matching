#ifndef SUITE_B_MATRIX_MARKET_H
#define SUITE_B_MATRIX_MARKET_H

#include <algorithm>
#include <charconv>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <system_error>
#include <vector>

// Common Matrix Market ingestion for the measured Suite B executable and the
// LEMON oracle.  Sharing this code is intentional: the solvers remain
// independent, but they must construct exactly the same normalized graph from
// the immutable input bytes.
namespace SuiteBMatrixMarket {

struct InputEdge {
  std::size_t u, v;
  long long weight;
};

inline bool edgeLess(const InputEdge& a, const InputEdge& b) {
  return a.u < b.u || (a.u == b.u && a.v < b.v);
}

inline bool asciiSpace(char c) {
  return c == ' ' || c == '\t' || c == '\n' || c == '\r' ||
         c == '\f' || c == '\v';
}

inline void skipSpaces(const char** cursor, const char* end) {
  while (*cursor != end && asciiSpace(**cursor)) ++*cursor;
}

inline bool parseUnsignedToken(const char** cursor, const char* end,
                               std::uint64_t* value) {
  skipSpaces(cursor, end);
  if (*cursor == end) return false;
  const char* tokenEnd = *cursor;
  while (tokenEnd != end && !asciiSpace(*tokenEnd)) ++tokenEnd;
  const std::from_chars_result parsed =
      std::from_chars(*cursor, tokenEnd, *value, 10);
  if (parsed.ec != std::errc() || parsed.ptr != tokenEnd) return false;
  *cursor = tokenEnd;
  return true;
}

inline bool parseSignedToken(const char** cursor, const char* end,
                             long long* value) {
  skipSpaces(cursor, end);
  if (*cursor == end) return false;
  const char* tokenEnd = *cursor;
  while (tokenEnd != end && !asciiSpace(*tokenEnd)) ++tokenEnd;
  const std::from_chars_result parsed =
      std::from_chars(*cursor, tokenEnd, *value, 10);
  if (parsed.ec != std::errc() || parsed.ptr != tokenEnd) return false;
  *cursor = tokenEnd;
  return true;
}

inline bool parseDimensions(const std::string& line, std::uint64_t* rows,
                            std::uint64_t* cols, std::uint64_t* entries) {
  const char* cursor = line.data();
  const char* end = cursor + line.size();
  if (!parseUnsignedToken(&cursor, end, rows) ||
      !parseUnsignedToken(&cursor, end, cols) ||
      !parseUnsignedToken(&cursor, end, entries)) return false;
  skipSpaces(&cursor, end);
  return cursor == end;
}

inline bool parseCoordinate(const std::string& line, std::uint64_t* row,
                            std::uint64_t* col, long long* weight) {
  const char* cursor = line.data();
  const char* end = cursor + line.size();
  if (!parseUnsignedToken(&cursor, end, row) ||
      !parseUnsignedToken(&cursor, end, col) ||
      !parseSignedToken(&cursor, end, weight)) return false;
  skipSpaces(&cursor, end);
  return cursor == end;
}

inline void stripCarriageReturn(std::string* line) {
  if (!line->empty() && line->back() == '\r') line->pop_back();
}

inline bool lineError(const char* path, std::size_t lineNumber,
                      const std::string& message, std::string* error) {
  *error = std::string(path) + ":" + std::to_string(lineNumber) + ": " +
           message;
  return false;
}

inline bool readMatrixMarket(const char* path, const std::string& graphKind,
                             std::size_t* n, std::vector<InputEdge>* edges,
                             std::string* error) {
  const char* expectedBanner = 0;
  if (graphKind == "general") {
    expectedBanner = "%%MatrixMarket matrix coordinate integer symmetric";
  } else if (graphKind == "bipartite") {
    expectedBanner = "%%MatrixMarket matrix coordinate integer general";
  } else {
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

  std::string line;
  std::size_t lineNumber = 1;
  if (!std::getline(file, line)) {
    if (file.bad()) {
      return lineError(path, lineNumber,
                       "I/O error while reading Matrix Market banner", error);
    }
    return lineError(path, lineNumber, "missing Matrix Market banner", error);
  }
  stripCarriageReturn(&line);
  if (line != expectedBanner) {
    return lineError(path, lineNumber,
                     std::string("expected exact banner '") + expectedBanner +
                     "'", error);
  }

  std::uint64_t rows64 = 0, cols64 = 0, announced64 = 0;
  bool haveDimensions = false;
  while (std::getline(file, line)) {
    ++lineNumber;
    stripCarriageReturn(&line);
    if (!line.empty() && line[0] == '%') continue;
    if (!parseDimensions(line, &rows64, &cols64, &announced64)) {
      return lineError(path, lineNumber,
                       "expected exactly three unsigned integers: rows cols nnz",
                       error);
    }
    haveDimensions = true;
    break;
  }
  if (!haveDimensions) {
    if (file.bad()) {
      return lineError(path, lineNumber + 1,
                       "I/O error while reading Matrix Market dimensions",
                       error);
    }
    return lineError(path, lineNumber + 1, "missing Matrix Market dimensions",
                     error);
  }

  const std::uint64_t sizeMax =
      static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max());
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
  const std::size_t announced = static_cast<std::size_t>(announced64);
  std::vector<InputEdge> parsedEdges;
  if (announced > parsedEdges.max_size()) {
    return lineError(path, lineNumber,
                     "declared nnz exceeds the edge container limit", error);
  }
  parsedEdges.reserve(announced);

  std::uint64_t rawEntries = 0;
  while (std::getline(file, line)) {
    ++lineNumber;
    stripCarriageReturn(&line);
    if (!line.empty() && line[0] == '%') continue;

    std::uint64_t row64 = 0, col64 = 0;
    long long weight = 0;
    if (!parseCoordinate(line, &row64, &col64, &weight)) {
      return lineError(path, lineNumber,
                       "expected exactly three integers: row column weight",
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
    if (weight < 0) {
      return lineError(path, lineNumber,
                       "file weight must be a nonnegative 64-bit integer", error);
    }

    std::size_t u = static_cast<std::size_t>(row64 - 1);
    std::size_t v = static_cast<std::size_t>(col64 - 1);
    if (graphKind == "bipartite") {
      v += rows;
    } else if (u == v) {
      continue;
    }
    if (u > v) std::swap(u, v);
    InputEdge edge = {u, v, weight};
    parsedEdges.push_back(edge);
  }
  if (file.bad()) {
    return lineError(path, lineNumber + 1,
                     "I/O error while reading coordinate records", error);
  }
  if (rawEntries != announced64) {
    return lineError(path, lineNumber + 1,
                     "unexpected EOF: declared nnz=" +
                     std::to_string(announced64) + " but read " +
                     std::to_string(rawEntries) + " coordinate records", error);
  }

  std::sort(parsedEdges.begin(), parsedEdges.end(), edgeLess);
  std::size_t out = 0;
  for (std::size_t i = 0; i < parsedEdges.size(); ++i) {
    if (out && parsedEdges[out - 1].u == parsedEdges[i].u &&
        parsedEdges[out - 1].v == parsedEdges[i].v) {
      if (parsedEdges[i].weight > parsedEdges[out - 1].weight)
        parsedEdges[out - 1].weight = parsedEdges[i].weight;
    } else {
      parsedEdges[out++] = parsedEdges[i];
    }
  }
  parsedEdges.resize(out);

  *n = graphKind == "general" ? rows : rows + cols;
  edges->swap(parsedEdges);
  return true;
}

}  // namespace SuiteBMatrixMarket

#endif  // SUITE_B_MATRIX_MARKET_H
