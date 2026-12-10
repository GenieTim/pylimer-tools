#pragma once

#include <Eigen/Dense>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

namespace pylimer_tools::utils {

inline std::string
to_string(const std::string& input)
{
  return input;
}

inline std::string
to_string(const std::string_view input)
{
  return std::string(input);
}

inline std::string
to_string(const char* const input)
{
  return input != nullptr ? std::string(input) : std::string();
}

inline std::string
to_string(const Eigen::Vector3d& input)
{
  return std::to_string(input[0]) + ", " + std::to_string(input[1]) + ", " +
         std::to_string(input[2]);
}

template<typename T1, typename T2>
inline std::string
to_string(const std::pair<T1, T2>& pair)
{
  using pylimer_tools::utils::to_string;
  using std::to_string;
  return "(" + to_string(pair.first) + ", " + to_string(pair.second) + ")";
}

template<typename Duration>
std::string
duration_to_string(Duration duration)
{
  const std::chrono::hours hours =
    std::chrono::duration_cast<std::chrono::hours>(duration);
  duration -= hours;
  const std::chrono::minutes minutes =
    std::chrono::duration_cast<std::chrono::minutes>(duration);
  duration -= minutes;
  const std::chrono::seconds seconds =
    std::chrono::duration_cast<std::chrono::seconds>(duration);
  duration -= seconds;
  const std::chrono::milliseconds milliseconds =
    std::chrono::duration_cast<std::chrono::milliseconds>(duration);

  std::ostringstream oss;
  oss << hours.count() << ":" << std::setw(2) << std::setfill('0')
      << minutes.count() << ":" << std::setw(2) << std::setfill('0')
      << seconds.count() << "." << std::setw(3) << std::setfill('0')
      << milliseconds.count();

  return oss.str();
}

inline static bool
isUpper(const std::string& str)
{
  for (size_t i = 0; i < str.length(); ++i) {
    if (!std::isupper(static_cast<unsigned char>(str[i]))) {
      return false;
    }
  }
  return true;
}

static inline std::string
removeAll(std::string& haystack, std::string needle)
{
  std::string::size_type i = haystack.find(needle);
  while (i != std::string::npos) {
    haystack.erase(i, needle.length());
    i = haystack.find(needle, i);
  }

  return haystack;
}

static inline std::string
removeAllRegex(const std::string& haystack,
               std::string pattern,
               const bool caseInsensitive = false)
{
  const std::regex reg(pattern,
                       caseInsensitive ? std::regex_constants::icase |
                                           std::regex_constants::ECMAScript
                                       : std::regex_constants::ECMAScript);
  return std::regex_replace(haystack, reg, "");
}

static inline bool
contains(const std::string& haystack, const std::string& needle)
{
  return haystack.find(needle) != std::string::npos;
}

template<class T, class A>
T
join(const A& begin, const A& end, const T& t)
{
  using pylimer_tools::utils::to_string;
  using std::to_string;
  T result;
  for (A it = begin; it != end; it++) {
    if (!result.empty()) {
      result.append(t);
    }
    result.append(to_string(*it));
  }
  return result;
}

inline constexpr std::string_view WHITESPACE_VIEW = " \n\r\t\f\v";
static const std::string WHITESPACE = " \n\r\t\f\v";

static inline std::string
ltrim(const std::string& s)
{
  const size_t start = s.find_first_not_of(WHITESPACE_VIEW);
  return (start == std::string::npos) ? "" : s.substr(start);
}

static inline std::string
rtrim(const std::string& s)
{
  const size_t end = s.find_last_not_of(WHITESPACE_VIEW);
  return (end == std::string::npos) ? "" : s.substr(0, end + 1);
}

static inline std::string
trim(const std::string& s)
{
  return rtrim(ltrim(s));
}

static inline std::string
rstrip(std::string haystack, const std::string& needle)
{
  const size_t pos = haystack.find(needle);
  if (pos != std::string::npos) {
    haystack.erase(pos);
  }
  return haystack;
}

static inline bool
startsWith(const std::string& haystack, const std::string& needle)
{
  return haystack.compare(0, needle.size(), needle) == 0;
}

static inline std::string_view
trimWhitespaceView(std::string_view sv)
{
  const size_t start = sv.find_first_not_of(WHITESPACE_VIEW);
  if (start == std::string_view::npos) {
    return std::string_view();
  }
  const size_t end = sv.find_last_not_of(WHITESPACE_VIEW);
  return sv.substr(start, end - start + 1);
}

static inline void
splitWhitespaceViewInto(const std::string_view sv,
                        std::vector<std::string_view>& out)
{
  out.clear();
  size_t pos = 0;
  while (pos < sv.size()) {
    const size_t start = sv.find_first_not_of(WHITESPACE_VIEW, pos);
    if (start == std::string_view::npos) {
      break;
    }
    const size_t end = sv.find_first_of(WHITESPACE_VIEW, start);
    if (end == std::string_view::npos) {
      out.push_back(sv.substr(start));
      break;
    }
    out.push_back(sv.substr(start, end - start));
    pos = end + 1;
  }
}

static inline std::vector<std::string_view>
splitWhitespaceView(const std::string_view sv)
{
  std::vector<std::string_view> tokens;
  splitWhitespaceViewInto(sv, tokens);
  return tokens;
}

inline bool
nextLineView(const char*& cursor,
             const char* const end,
             std::string_view& lineOut) noexcept
{
  if (cursor >= end) {
    lineOut = std::string_view();
    return false;
  }
  const void* const nl =
    std::memchr(cursor, '\n', static_cast<size_t>(end - cursor));
  if (nl == nullptr) {
    size_t len = static_cast<size_t>(end - cursor);
    if (len > 0 && cursor[len - 1] == '\r') {
      --len;
    }
    lineOut = std::string_view(cursor, len);
    cursor = end;
    return true;
  }
  const char* const nlPtr = static_cast<const char*>(nl);
  size_t len = static_cast<size_t>(nlPtr - cursor);
  if (len > 0 && cursor[len - 1] == '\r') {
    --len;
  }
  lineOut = std::string_view(cursor, len);
  cursor = nlPtr + 1;
  return true;
}

inline bool
nextTokenView(std::string_view& sv, std::string_view& tokenOut) noexcept
{
  const size_t start = sv.find_first_not_of(WHITESPACE_VIEW);
  if (start == std::string_view::npos) {
    sv = std::string_view();
    tokenOut = std::string_view();
    return false;
  }
  sv.remove_prefix(start);
  const size_t end = sv.find_first_of(WHITESPACE_VIEW);
  if (end == std::string_view::npos) {
    tokenOut = sv;
    sv = std::string_view();
    return true;
  }
  tokenOut = sv.substr(0, end);
  sv.remove_prefix(end + 1);
  return true;
}

static inline std::string_view
trimLineOmitCommentView(std::string_view line)
{
  const size_t start = line.find_first_not_of(WHITESPACE_VIEW);
  if (start == std::string_view::npos) {
    return std::string_view();
  }
  line.remove_prefix(start);
  const size_t commentPos = line.find('#');
  if (commentPos != std::string_view::npos) {
    line = line.substr(0, commentPos);
  }
  while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) {
    line.remove_suffix(1);
  }
  return line;
}

static inline std::string_view
trimLineOmitCommentAndWhitespaceView(const std::string_view line)
{
  return trimWhitespaceView(trimLineOmitCommentView(line));
}

static inline std::string
trimLineOmitComment(std::string_view line)
{
  return std::string(trimLineOmitCommentView(line));
}

static inline std::string
trimLineOmitComment(const char* line)
{
  return std::string(trimLineOmitCommentView(std::string_view(line)));
}

static inline std::vector<std::string>
split(const std::string& s, const char delim)
{
  std::vector<std::string> result;
  std::stringstream ss(s);
  std::string item;

  while (getline(ss, item, delim)) {
    result.push_back(item);
  }

  return result;
}

static inline int
split(std::vector<std::string>& res,
      std::string s,
      const std::string& delimiter)
{
  size_t pos_start = 0, pos_end, delim_len = delimiter.length();
  std::string token;

  size_t res_idx = 0;
  while ((pos_end = s.find(delimiter, pos_start)) != std::string::npos) {
    token = s.substr(pos_start, pos_end - pos_start);
    pos_start = pos_end + delim_len;
    if (!token.empty()) {
      if (res_idx >= res.size()) {
        res.push_back(token);
      } else {
        res[res_idx] = token;
      }
      res_idx += 1;
    }
  }
  if (res_idx >= res.size()) {
    res.push_back(s.substr(pos_start));
  } else {
    res[res_idx] = s.substr(pos_start);
  }
  res_idx += 1;
  return static_cast<int>(res_idx);
}

inline bool
isWhitespace(const char c)
{
  return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\f' ||
         c == '\v';
}

inline void
skipWhitespace(const char*& p)
{
  while (isWhitespace(*p)) {
    ++p;
  }
}

inline void
skipWhitespace(const char*& p, const char* const end)
{
  while (p < end && isWhitespace(*p)) {
    ++p;
  }
}

inline bool
isNumericTokenBoundary(const char c)
{
  return c == '\0' || isWhitespace(c) || c == '#';
}

inline bool
hasRemainingTokens(const char* cursor)
{
  skipWhitespace(cursor);
  return *cursor != '\0' && *cursor != '#';
}

inline bool
hasRemainingTokens(const std::string_view sv)
{
  const char* cursor = sv.data();
  const char* const end = cursor + sv.size();
  skipWhitespace(cursor, end);
  return cursor < end && *cursor != '#';
}

inline bool
isDecimalUnderflow(const char* scan, const char* const tokEnd)
{
  if (scan < tokEnd && (*scan == '-' || *scan == '+')) {
    ++scan;
  }
  const char* expPtr = scan;
  while (expPtr < tokEnd && *expPtr != 'e' && *expPtr != 'E') {
    ++expPtr;
  }
  const char* dotPtr = scan;
  while (dotPtr < expPtr && *dotPtr != '.') {
    ++dotPtr;
  }
  const char* firstNonZero = nullptr;
  for (const char* c = scan; c < expPtr; ++c) {
    if (*c >= '1' && *c <= '9') {
      firstNonZero = c;
      break;
    }
  }
  if (firstNonZero == nullptr) {
    return true;
  }
  const long long sigMag = (firstNonZero < dotPtr)
                             ? static_cast<long long>(dotPtr - firstNonZero - 1)
                             : -static_cast<long long>(firstNonZero - dotPtr);
  long long expVal = 0;
  if (expPtr + 1 < tokEnd) {
    const char* eScan = expPtr + 1;
    bool negExp = false;
    if (*eScan == '+' || *eScan == '-') {
      negExp = (*eScan == '-');
      ++eScan;
    }
    constexpr long long clampExp = 100000000LL;
    while (eScan < tokEnd && *eScan >= '0' && *eScan <= '9') {
      if (expVal < clampExp) {
        expVal = (expVal * 10) + (*eScan - '0');
      }
      ++eScan;
    }
    if (negExp) {
      expVal = -expVal;
    }
  }
  return (sigMag + expVal) < 0;
}

enum class FloatParsePolicy
{
  FINITE_ONLY,
  ALLOW_NAN
};

template<typename T>
concept HasStdFromChars =
  requires(const char* a, const char* b, T& v) { std::from_chars(a, b, v); };

template<typename T>
inline bool
parseNumericToken(
  const char*& p,
  const char* const end,
  T& out,
  const FloatParsePolicy floatPolicy = FloatParsePolicy::FINITE_ONLY)
{
  static_assert(std::is_arithmetic_v<T> && !std::is_same_v<T, bool>,
                "parseNumericToken requires a numeric arithmetic type");

  const char* scan = p;
  skipWhitespace(scan, end);
  if (scan >= end) {
    return false;
  }

  // std::from_chars rejects a leading '+', whereas LAMMPS inputs and strtod/
  // strtoll accept it. Strip a single leading '+' only when followed by a valid
  // non-sign, non-whitespace character.
  if (*scan == '+' && scan + 1 < end && scan[1] != '-' && scan[1] != '+' &&
      !isWhitespace(scan[1])) {
    ++scan;
  }

  if constexpr (std::is_floating_point_v<T>) {
    const bool isNegative = (*scan == '-');
    const auto isAcceptableFloat = [floatPolicy](const T v) -> bool {
      return std::isfinite(v) ||
             (floatPolicy == FloatParsePolicy::ALLOW_NAN && std::isnan(v));
    };
    if constexpr (HasStdFromChars<T>) {
      T val{};
      const std::from_chars_result res = std::from_chars(scan, end, val);
      if (res.ptr != end && !isNumericTokenBoundary(*res.ptr)) {
        return false;
      }
      if (res.ec == std::errc{}) {
        if (!isAcceptableFloat(val)) {
          return false;
        }
        out = val;
        p = res.ptr;
        return true;
      }
      if (res.ec == std::errc::result_out_of_range && res.ptr > scan &&
          isDecimalUnderflow(scan, res.ptr)) {
        out = isNegative ? -static_cast<T>(0) : static_cast<T>(0);
        p = res.ptr;
        return true;
      }
      return false;
    } else {
      const char* tokEnd = scan;
      while (tokEnd < end && !isNumericTokenBoundary(*tokEnd)) {
        ++tokEnd;
      }
      if (tokEnd == scan) {
        return false;
      }
      const char* unsignedStart = (*scan == '-') ? (scan + 1) : scan;
      if (tokEnd - unsignedStart >= 2 && unsignedStart[0] == '0' &&
          (unsignedStart[1] == 'x' || unsignedStart[1] == 'X')) {
        return false;
      }
      const size_t tokLen = static_cast<size_t>(tokEnd - scan);
      char stackBuf[128];
      std::string heapBuf;
      const char* cStr = nullptr;
      if (tokLen < sizeof(stackBuf)) {
        std::memcpy(stackBuf, scan, tokLen);
        stackBuf[tokLen] = '\0';
        cStr = stackBuf;
      } else {
        heapBuf.assign(scan, tokLen);
        cStr = heapBuf.c_str();
      }
      char* endptr = nullptr;
      errno = 0;
      T val{};
      if constexpr (std::is_same_v<T, float>) {
        val = std::strtof(cStr, &endptr);
      } else if constexpr (std::is_same_v<T, long double>) {
        val = std::strtold(cStr, &endptr);
      } else {
        val = static_cast<T>(std::strtod(cStr, &endptr));
      }
      if (endptr != cStr + tokLen || !isAcceptableFloat(val)) {
        return false;
      }
      if (errno == ERANGE && std::abs(val) > static_cast<T>(1)) {
        return false;
      }
      out = val;
      p = tokEnd;
      return true;
    }
  } else {
    T val{};
    const std::from_chars_result res = std::from_chars(scan, end, val, 10);
    if (res.ec != std::errc{} ||
        (res.ptr != end && !isNumericTokenBoundary(*res.ptr))) {
      return false;
    }
    out = val;
    p = res.ptr;
    return true;
  }
}

template<typename T>
inline bool
parseNumericToken(const char*& p, T& out)
{
  const char* scan = p;
  skipWhitespace(scan);
  const char* tokEnd = scan;
  while (!isNumericTokenBoundary(*tokEnd)) {
    ++tokEnd;
  }
  if (!parseNumericToken(scan, tokEnd, out)) {
    return false;
  }
  p = scan;
  return true;
}

template<typename T>
inline bool
parseNumericToken(
  std::string_view& sv,
  T& out,
  const FloatParsePolicy floatPolicy = FloatParsePolicy::FINITE_ONLY)
{
  const char* p = sv.data();
  const char* const end = p + sv.size();
  if (!parseNumericToken(p, end, out, floatPolicy)) {
    return false;
  }
  sv.remove_prefix(static_cast<size_t>(p - sv.data()));
  return true;
}

class CsvTokenizer
{

public:
  explicit CsvTokenizer(const std::string_view subject,
                        const size_t maxNrToRead = 0)
    : source(subject)
  {
    if (maxNrToRead > 0) {
      this->tokenSpans.reserve(maxNrToRead);
    }
    constexpr std::string_view separators = " ,;\t\r\n";
    const std::string_view text(this->source);
    size_t start = text.find_first_not_of(separators);
    while (start != std::string_view::npos) {
      const size_t end = text.find_first_of(separators, start);
      if (end == std::string_view::npos) {
        this->tokenSpans.emplace_back(start, text.size() - start);
        break;
      }
      this->tokenSpans.emplace_back(start, end - start);
      if (maxNrToRead > 0 && this->tokenSpans.size() >= maxNrToRead) {
        break;
      }
      start = text.find_first_not_of(separators, end + 1);
    }
  }

  [[nodiscard]] size_t getLength() const { return this->tokenSpans.size(); }

  template<typename OUT>
  inline OUT get([[maybe_unused]] const size_t index) const
  {
    []<bool flag = false>() {
      static_assert(flag, "Unsupported type for CsvTokenizer::get<OUT>");
    }();
  }

private:
  [[nodiscard]] std::string_view getTokenView(const size_t index) const
  {
    if (this->tokenSpans.size() <= index) {
      throw std::runtime_error("Index " + std::to_string(index) +
                               " out of bounds when parsing string '" +
                               this->source + "'");
    }
    const std::pair<size_t, size_t>& span = this->tokenSpans[index];
    return std::string_view(this->source).substr(span.first, span.second);
  }

  std::string source;
  std::vector<std::pair<size_t, size_t>> tokenSpans;
};

template<>
inline std::string
CsvTokenizer::get<std::string>(const size_t index) const
{
  return std::string(this->getTokenView(index));
}

#define MAKE_CSV_NUMERIC_GET(TYPE)                                             \
  template<>                                                                   \
  inline TYPE CsvTokenizer::get<TYPE>(const size_t index) const                \
  {                                                                            \
    const std::string_view rawToken = this->getTokenView(index);               \
    std::string_view cursor = rawToken;                                        \
    TYPE val{};                                                                \
    if (!parseNumericToken(cursor, val) || hasRemainingTokens(cursor)) {       \
      throw std::runtime_error("Failed to convert token '" +                   \
                               std::string(rawToken) + "' to " #TYPE);         \
    }                                                                          \
    return val;                                                                \
  }

MAKE_CSV_NUMERIC_GET(double)
MAKE_CSV_NUMERIC_GET(long double)
MAKE_CSV_NUMERIC_GET(float)
MAKE_CSV_NUMERIC_GET(int)
MAKE_CSV_NUMERIC_GET(long int)
MAKE_CSV_NUMERIC_GET(unsigned int)
MAKE_CSV_NUMERIC_GET(unsigned long int)
#undef MAKE_CSV_NUMERIC_GET

template<typename OUT>
inline std::vector<OUT>
parseTypesInLine(const std::string& line, const int nToRead = -1)
{
  if (nToRead == 0) {
    return {};
  }
  std::vector<OUT> resultnumbers;
  const CsvTokenizer tokenizer =
    (nToRead > 0) ? CsvTokenizer(line, static_cast<size_t>(nToRead))
                  : CsvTokenizer(line);
  resultnumbers.reserve(tokenizer.getLength());
  for (size_t i = 0; i < tokenizer.getLength(); ++i) {
    resultnumbers.push_back(tokenizer.get<OUT>(i));
  }
  return resultnumbers;
}
} // namespace pylimer_tools::utils
