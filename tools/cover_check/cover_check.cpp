// cover_check: test whether a cover spells exactly the K-windows that the
// haplotypes of a graph spell.
//
// usage: cover_check [-k K] [-t THREADS] [-e N_EXAMPLES] GRAPH.gbz COVER.fa[.gz] [MORE.fa ...]
//
// Run it with -h for the options, the exit statuses and the default K.
//
// A cover is a set of FASTA records that stands in for a pangenome graph, so
// that a linear scanner can search the graph. The scan finds every site of K
// bases in the haplotypes, and nothing else, when the set H of windows that the
// haplotypes spell equals the set C of windows that the records spell. We
// compute both sets. We report H - C, the MISSING windows, which a scan of the
// cover would miss. We also report C - H, the PHANTOM windows, which a scan
// would find although no haplotype has them.
//
// A window and its reverse complement count as one window. Every byte other
// than A, C, G or T, in either case, counts as N, and N is its own complement,
// which is how scan.py reads bases: it gives every such byte one code and lets
// no code match it. Windows at an assembly gap are therefore compared rather
// than skipped. A window never spans two records.
//
// H holds the windows that gbwtgraph::for_each_haplotype_window() reports. It
// reads every path in the GBWT of the graph, reference paths included, and
// reads each one as linear, so a window across the start of a circular path is
// not in H.
//
// The graph is normally the gref-bearing one that `vg paths -u` writes, since
// that is the graph `vg unitigs -r` needs and the one the cover's gref records
// come out of. Its gref paths add nothing to H: a fragment is an interval of a
// haplotype path, so every window a fragment spells is one that haplotype
// spells. Measured on chrY, H is the same to the digit with and without the
// 521 gref paths of that graph.
//
// What those paths do cost is half of one direction. Write G for the windows
// of the gref paths. Then H = H_true + G, and the cover holds G, so
// MISSING = H - C equals H_true - C either way, and PHANTOM = C - H still
// catches a tig that no haplotype spells. What it cannot catch is a gref
// fragment that no haplotype spells, because the cover's gref records come
// from those same paths, so such a fragment would vouch for itself. To check
// that too, pass the graph the cover was built from, which holds only
// haplotypes and references.
//
// Memory holds the distinct windows of each side, 8 bytes each, so a run takes
// one chromosome rather than a whole genome.
//
// Exit status: 0 if H equals C, 1 if not, and 2 if the run could not answer:
// a usage error, an input it cannot read, or memory it cannot get.
// The last line of the output starts with "VERDICT PASS" or "VERDICT FAIL".

#include <gbwtgraph/gbwtgraph.h>
#include <gbwtgraph/gbz.h>
#include <omp.h>
#include <sys/resource.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// The prefix vg gives the paths of a gref cover (GrefCover::gref_prefix).
const char* GREF_PREFIX = "gref_";

// A tally of windows, with separate counts for windows with and without an N.
struct WindowCount {
  size_t without_n = 0;
  size_t with_n = 0;

  size_t total() const { return without_n + with_n; }
  void add(bool has_n) { ++(has_n ? with_n : without_n); }
};

// A coder that turns each K-window of a sequence into a 64-bit key, and a key
// back into its window.
//
// A key is a window read as a base-5 number, first base most significant, with
// the digits A=0, C=1, N=2, G=3, T=4. In this order the complement of digit d
// is 4 - d. A window and its reverse complement share one key, the smaller of
// their two numbers. Since 5^27 < 2^63, bit 63 is free for K <= 27. We set it
// in the key of every window that holds an N, so sorted keys list all windows
// without N before all windows with N.
class WindowCodec {
public:
  // The largest K whose windows fit below bit 63.
  static constexpr size_t MAX_K = 27;

  // Make a coder for windows of 1 to MAX_K bases.
  explicit WindowCodec(size_t length) : k(length) {
    for (size_t i = 1; i < k; i++) { first_place *= 5; }
  }

  size_t window_length() const { return k; }

  // Call f(key) for each K-window of the sequence, left to right.
  template<typename F>
  void for_each_key(const std::string& sequence, F f) const {
    uint64_t forward = 0;  // The window, as a number.
    uint64_t reverse = 0;  // The reverse complement of the window, as a number.
    size_t since_n = 0;    // Bases read since the last N.
    for (size_t i = 0; i < sequence.size(); i++) {
      uint64_t d = digit(sequence[i]);
      // Drop the first base of the window before shifting, so the number
      // stays below 5^K and cannot overflow.
      if (i >= k) { forward -= digit(sequence[i - k]) * first_place; }
      forward = forward * 5 + d;
      // The complement of the new base becomes the first base of the reverse
      // complement. The complement of the departing base falls off its end.
      reverse = reverse / 5 + (4 - d) * first_place;
      since_n = (d == N_DIGIT) ? 0 : since_n + 1;
      if (i + 1 >= k) {
        // The window holds an N if the last N is among its K bases.
        uint64_t key = std::min(forward, reverse);
        f(since_n < k ? (key | N_FLAG) : key);
      }
    }
  }

  // Return the window of a key, in the orientation with the smaller number.
  std::string decode(uint64_t key) const {
    std::string window(k, 'N');
    key &= ~N_FLAG;
    for (size_t i = k; i-- > 0; key /= 5) { window[i] = "ACNGT"[key % 5]; }
    return window;
  }

  static bool has_n(uint64_t key) { return (key & N_FLAG) != 0; }

  // Count sorted keys by whether their windows hold an N.
  static WindowCount count(const std::vector<uint64_t>& sorted_keys) {
    auto first_with_n = std::lower_bound(sorted_keys.begin(), sorted_keys.end(), N_FLAG);
    WindowCount result;
    result.without_n = static_cast<size_t>(first_with_n - sorted_keys.begin());
    result.with_n = static_cast<size_t>(sorted_keys.end() - first_with_n);
    return result;
  }

private:
  static constexpr uint64_t N_DIGIT = 2;
  static constexpr uint64_t N_FLAG = uint64_t(1) << 63;

  // Return the digit of a byte of sequence. Every byte other than A, C, G or T is N.
  static uint64_t digit(char base) {
    switch (base) {
      case 'A': case 'a': return 0;
      case 'C': case 'c': return 1;
      case 'G': case 'g': return 3;
      case 'T': case 't': return 4;
      default: return N_DIGIT;
    }
  }

  size_t k;
  uint64_t first_place = 1;  // 5^(K-1), the place value of the first base of a window.
};

// Return the sorted union of two sorted lists of distinct keys.
std::vector<uint64_t> unite(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b) {
  std::vector<uint64_t> result;
  result.reserve(a.size() + b.size());
  std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(result));
  return result;
}

// A builder that collects the keys of the windows one thread reads into a
// sorted list of distinct keys, and counts those windows.
//
// New keys wait in an unsorted buffer. When the buffer is full, we sort it,
// drop repeats, and merge it into the sorted list. One builder therefore grows
// with the number of distinct windows its own thread read, not with the number
// of windows it read.
class WindowSetBuilder {
public:
  WindowSetBuilder() { buffer.reserve(MIN_BUFFER); }

  void add(uint64_t key) {
    windows.add(WindowCodec::has_n(key));
    buffer.push_back(key);
    if (buffer.size() == buffer.capacity()) { merge_buffer(); }
  }

  // Return the number of windows added, counting repeats.
  const WindowCount& window_count() const { return windows; }

  // Return the sorted distinct keys of all windows added, and free the memory of the builder.
  std::vector<uint64_t> take_keys() {
    merge_buffer();
    std::vector<uint64_t>().swap(buffer);
    return std::move(sorted);
  }

private:
  // Every thread reserves this much before reading a window, so the floor is
  // paid per thread on a graph of any size. Above a quarter of a million
  // distinct keys per thread the rule below takes over, and under it a merge
  // copies at most a couple of megabytes.
  static constexpr size_t MIN_BUFFER = size_t(1) << 16;

  void merge_buffer() {
    std::sort(buffer.begin(), buffer.end());
    buffer.erase(std::unique(buffer.begin(), buffer.end()), buffer.end());
    sorted = unite(sorted, buffer);
    buffer.clear();
    // A merge copies the whole sorted list. Letting the buffer grow to a
    // quarter of the list keeps that copying proportional to the keys added.
    buffer.reserve(std::max(MIN_BUFFER, sorted.size() / 4));
  }

  std::vector<uint64_t> sorted;  // Distinct keys, ascending.
  std::vector<uint64_t> buffer;  // Keys added since the last merge.
  WindowCount windows;           // Windows added, counting repeats.
};

// The distinct keys of the windows that a graph or a cover spells, sorted, and
// the number of windows read to find them.
struct WindowSet {
  std::vector<uint64_t> keys;
  WindowCount windows;
  // Whether the graph these windows came from carries the cover's own gref
  // paths. It decides what PHANTOM proves, so the verdict line says it rather
  // than leaving it in a notice earlier in the output that a reader keeping
  // the verdict alone does not keep.
  bool gref_in_graph = false;
};

// Merge the keys and counts that the builders of all threads collected. We
// empty one builder before taking the next, so the keys of at most one builder
// are held twice at once.
WindowSet unite(std::vector<WindowSetBuilder>& builders) {
  WindowSet result;
  for (WindowSetBuilder& builder : builders) {
    result.keys = unite(result.keys, builder.take_keys());
    result.windows.without_n += builder.window_count().without_n;
    result.windows.with_n += builder.window_count().with_n;
  }
  // Each merge reserved the sum of the two lists, so the finished list holds
  // more memory than its keys need, and it is held while the other side is
  // read. We give the slack back here, where the builders are already empty.
  result.keys.shrink_to_fit();
  return result;
}

// Return the builder of the calling thread.
//
// Both loops below run their callbacks on OpenMP threads, so
// omp_get_thread_num() gives each of them a builder no other thread touches.
// A gbwtgraph that ran the callback on a thread of its own making would give
// every call thread 0, and the threads would race, so we stop instead.
WindowSetBuilder& own_builder(std::vector<WindowSetBuilder>& builders) {
  size_t thread = static_cast<size_t>(omp_get_thread_num());
  if (thread >= builders.size()) {
    std::fprintf(stderr, "cover_check: thread %zu has no builder of its own\n", thread);
    // We are inside a parallel region, which an exception would leave through
    // std::terminate anyway.
    std::_Exit(2);
  }
  return builders[thread];
}

// The paths of a graph, counted by sense, and those named like gref fragments.
struct PathCensus {
  size_t haplotype = 0;
  size_t reference = 0;
  size_t generic = 0;
  size_t gref = 0;
  std::string first_gref;  // The name of one gref path, to put in a message.
};

// Count the paths of a graph by sense, and find the paths named like gref
// fragments, whose presence would leave PHANTOM unable to fail.
PathCensus path_census(const gbwtgraph::GBZ& gbz) {
  PathCensus census;
  gbz.graph.for_each_path_matching(nullptr, nullptr, nullptr,
    [&](const handlegraph::path_handle_t& path) {
      switch (gbz.graph.get_sense(path)) {
        case handlegraph::PathSense::HAPLOTYPE: census.haplotype++; break;
        case handlegraph::PathSense::REFERENCE: census.reference++; break;
        default: census.generic++; break;
      }
      std::string name = gbz.graph.get_path_name(path);
      if (name.compare(0, std::strlen(GREF_PREFIX), GREF_PREFIX) == 0) {
        if (census.gref++ == 0) { census.first_gref = name; }
      }
    });
  return census;
}

// Read the windows that the haplotypes of a GBZ graph spell.
//
// for_each_haplotype_window() hands each thread strings that paths spell. Each
// string starts at the start of a node and runs at most K - 1 bases past the
// end of the node. A window can lie in several strings, so the window count
// counts it once for each string.
// Throws std::runtime_error if the graph cannot be read.
WindowSet haplotype_windows(const std::string& gbz_path, const WindowCodec& codec, size_t threads) {
  std::vector<WindowSetBuilder> builders(threads);
  bool gref_in_graph = false;
  {
    // The graph goes out of scope at the end of this block, which frees its
    // memory before we unite the keys.
    gbwtgraph::GBZ gbz;
    std::ifstream in(gbz_path, std::ios::binary);
    if (!in) { throw std::runtime_error("cannot open " + gbz_path); }
    gbz.simple_sds_load(in);
    PathCensus census = path_census(gbz);
    gref_in_graph = census.gref > 0;
    std::fprintf(stderr, "cover_check: %s has %zu haplotype, %zu reference and %zu generic paths",
                 gbz_path.c_str(), census.haplotype, census.reference, census.generic);
    if (census.gref > 0) {
      std::fprintf(stderr, ", %zu of them named %s*, such as %s\n", census.gref, GREF_PREFIX,
                   census.first_gref.c_str());
      // Say what the gref paths cost, since this is the usual input and the
      // reader should not have to work it out: MISSING is unaffected, and
      // PHANTOM keeps its hold on the tigs but not on the gref itself.
      std::fputs("cover_check: those are the cover's own fragments, so MISSING is unchanged by"
                 " them, and PHANTOM cannot see a gref fragment that no haplotype spells. Pass"
                 " the graph the cover was built from to check that too.\n", stderr);
    } else {
      std::fputc('\n', stderr);
    }
    gbwtgraph::for_each_haplotype_window(gbz.graph, codec.window_length(),
      [&](const std::vector<handlegraph::handle_t>&, const std::string& sequence) {
        WindowSetBuilder& builder = own_builder(builders);
        codec.for_each_key(sequence, [&](uint64_t key) { builder.add(key); });
      }, true);
  }
  WindowSet result = unite(builders);
  result.gref_in_graph = gref_in_graph;
  return result;
}

// Cut the ASCII whitespace off both ends of a line, as Python's bytes.strip()
// does, because scan.py strips each line of FASTA that way. A byte left inside
// the line, such as a lone carriage return, stays and counts as an N.
void strip(std::string& line) {
  const char* space = " \t\n\v\f\r";
  size_t end = line.find_last_not_of(space);
  if (end == std::string::npos) {
    line.clear();
    return;
  }
  line.erase(end + 1);
  line.erase(0, line.find_first_not_of(space));
}

// Call f(sequence) for each record of a FASTA file, which may be gzipped. The
// sequence of a record is its lines stripped and joined.
//
// A line starting with '>' starts a record, as it does for scan.py, which
// tests the line before stripping it.
// Throws std::runtime_error if the file cannot be read, has sequence before
// its first header, or is compressed under a name scan.py would not
// decompress.
template<typename F>
void for_each_fasta_record(const std::string& path, F f) {
  std::unique_ptr<gzFile_s, int (*)(gzFile)> in(gzopen(path.c_str(), "rb"), gzclose);
  if (!in) { throw std::runtime_error("cannot open " + path); }
  gzbuffer(in.get(), 1 << 20);
  // scan.py decompresses a file named .gz and reads any other file as it
  // stands, so a compressed file under another name holds no records for it.
  bool named_gz = path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
  if (gzdirect(in.get()) == 0 && !named_gz) {
    throw std::runtime_error(path + " is gzip-compressed but not named .gz, so scan.py would read"
                             " no records from it");
  }
  std::string sequence, line;
  bool in_record = false;  // We have read a header.
  auto end_line = [&]() {
    bool header = !line.empty() && line[0] == '>';
    strip(line);
    if (header) {
      // A header starts a new record. We keep no names, because only the
      // sequences of the records are compared.
      if (in_record) { f(sequence); }
      sequence.clear();
      in_record = true;
    } else if (!line.empty()) {
      if (!in_record) { throw std::runtime_error(path + " has sequence before its first header"); }
      sequence += line;
    }
    line.clear();
  };
  for (int c; (c = gzgetc(in.get())) != -1;) {
    if (c == '\n') {
      end_line();
    } else {
      line.push_back(static_cast<char>(c));
    }
  }
  end_line();
  int error;
  gzerror(in.get(), &error);
  if (error != Z_OK) { throw std::runtime_error("cannot read " + path); }
  if (in_record) { f(sequence); }
}

// Read the windows that the records of FASTA files spell.
//
// We cut each record into pieces of at most 1 Mbp that overlap by K - 1 bases,
// so threads can share a long record. Each window of the record lies in
// exactly one piece. We read the pieces in batches of about 64 Mbp, so the
// bases held at once do not grow with the size of the cover.
// Throws std::runtime_error if a file cannot be read.
WindowSet cover_windows(const std::vector<std::string>& paths, const WindowCodec& codec, size_t threads) {
  const size_t piece_length = size_t(1) << 20, batch_length = size_t(64) << 20;
  const size_t k = codec.window_length();
  std::vector<WindowSetBuilder> builders(threads);
  std::vector<std::string> pieces;
  size_t held = 0;
  auto read_batch = [&]() {
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < pieces.size(); i++) {
      WindowSetBuilder& builder = own_builder(builders);
      codec.for_each_key(pieces[i], [&](uint64_t key) { builder.add(key); });
    }
    pieces.clear();
    held = 0;
  };
  for (const std::string& path : paths) {
    for_each_fasta_record(path, [&](const std::string& sequence) {
      for (size_t start = 0; start + k <= sequence.size(); start += piece_length - (k - 1)) {
        pieces.push_back(sequence.substr(start, piece_length));
        held += pieces.back().size();
        // Inside the loop, because one record can be longer than a batch: a
        // gref cover holds the reference path of a whole chromosome as one
        // fragment, and cutting that up before reading any of it would hold a
        // second copy of it. A batch read here keeps `start`, `sequence` and
        // the pieces still to come, and no window moves between pieces.
        if (held >= batch_length) { read_batch(); }
      }
    });
  }
  read_batch();
  std::vector<std::string>().swap(pieces);
  return unite(builders);
}

// What the report says about one difference: how many windows it holds, how
// many of those hold an N, and the first few in key order.
struct Difference {
  WindowCount count;
  std::vector<uint64_t> examples;
};

// An output iterator that counts the keys written to it and keeps the first
// few. It holds a difference of any size in the space of its examples, where
// a list of the keys would be as big as the two sets being compared.
class DifferenceSink {
public:
  using iterator_category = std::output_iterator_tag;
  using value_type = void;
  using difference_type = std::ptrdiff_t;
  using pointer = void;
  using reference = void;

  DifferenceSink(Difference& into, size_t examples) : into(&into), examples(examples) {}

  DifferenceSink& operator*() { return *this; }
  DifferenceSink& operator++() { return *this; }
  DifferenceSink& operator++(int) { return *this; }

  // Take one key of the difference. std::set_difference writes in key order,
  // so the keys kept here are the first ones in key order.
  DifferenceSink& operator=(uint64_t key) {
    into->count.add(WindowCodec::has_n(key));
    if (into->examples.size() < examples) { into->examples.push_back(key); }
    return *this;
  }

private:
  Difference* into;
  size_t examples;
};

// Return what the report says about the keys of the sorted list a that are
// not in the sorted list b.
Difference difference(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b, size_t examples) {
  Difference result;
  std::set_difference(a.begin(), a.end(), b.begin(), b.end(), DifferenceSink(result, examples));
  return result;
}

// Print the comparison of the haplotype windows and the cover windows, with
// up to `examples` windows of each difference. The examples are the first ones
// in key order, which is A < C < N < G < T, so they come from one corner of
// the window space rather than from across it.
// Return the exit status: 0 if the two sets are equal, and 1 if not.
int report(const WindowSet& haplotypes, const WindowSet& cover, const WindowCodec& codec, size_t examples) {
  Difference missing = difference(haplotypes.keys, cover.keys, examples);
  Difference phantom = difference(cover.keys, haplotypes.keys, examples);
  auto print_count = [](const char* label, const WindowCount& count) {
    std::printf("%-20s %12zu %12zu %12zu\n", label, count.total(), count.without_n, count.with_n);
  };
  auto print_examples = [&](const char* label, const std::vector<uint64_t>& keys) {
    for (size_t i = 0; i < std::min(examples, keys.size()); i++) {
      std::printf("%s %s\n", label, codec.decode(keys[i]).c_str());
    }
  };
  std::printf("K %zu\n%-20s %12s %12s %12s\n", codec.window_length(), "#windows", "total", "without_N", "with_N");
  // A window of the graph is read once for each string that holds it, so this
  // row counts a window several times. The cover's row counts each window of
  // each record once.
  print_count("graph_windows_read", haplotypes.windows);
  print_count("cover_windows", cover.windows);
  print_count("haplotype_distinct", WindowCodec::count(haplotypes.keys));
  print_count("cover_distinct", WindowCodec::count(cover.keys));
  print_count("MISSING", missing.count);
  print_count("PHANTOM", phantom.count);
  print_examples("MISSING_example", missing.examples);
  print_examples("PHANTOM_example", phantom.examples);
  bool equal = missing.count.total() == 0 && phantom.count.total() == 0;
  // A gref-bearing graph spells every window its own gref records spell, so
  // on one of those PHANTOM can only catch a junction tig no haplotype
  // spells. Saying which of the two was tested keeps a PASS from being read
  // as the stronger claim.
  std::printf("VERDICT %s K=%zu MISSING=%zu PHANTOM=%zu PHANTOM_SCOPE=%s\n",
              equal ? "PASS" : "FAIL", codec.window_length(),
              missing.count.total(), phantom.count.total(),
              haplotypes.gref_in_graph ? "tigs-only-graph-carries-gref" : "whole-cover");
  return equal ? 0 : 1;
}

const char* USAGE =
  "usage: cover_check [-k K] [-t THREADS] [-e N_EXAMPLES] GRAPH.gbz COVER.fa[.gz] [MORE.fa ...]\n"
  "Test whether the FASTA records spell exactly the K-windows that the haplotypes\n"
  "of the graph spell. A window and its reverse complement count as one.\n"
  "The graph may be the gref-bearing one vg paths -u writes, whose gref paths add\n"
  "nothing to the windows; it then cannot catch a gref fragment no haplotype\n"
  "spells, which the graph the cover was built from does catch.\n"
  "  -k K           window length, 1 to 27 [23]\n"
  "  -t THREADS     threads [all available]\n"
  "  -e N_EXAMPLES  windows to print from each difference [5]\n"
  "  -h             print this message\n"
  "K must be the k the cover's junction tigs were built with, since a tig\n"
  "carries only K-1 bases of flank: checking at a larger K reports windows as\n"
  "MISSING that no cover of that k could hold.\n"
  "Exit status: 0 if the sets are equal, 1 if not, 2 if the run could not\n"
  "answer: a usage error, an input it cannot read, or memory it cannot get.\n";

// Read a count of up to 9 digits from an option argument. Return false if it is not one.
bool parse_count(const char* text, size_t& value) {
  size_t digits = std::strspn(text, "0123456789");
  if (digits == 0 || digits > 9 || text[digits] != '\0') { return false; }
  value = std::strtoull(text, nullptr, 10);
  return true;
}

// Print to stderr how long the run has taken, and its peak memory so far.
void log_progress(const char* stage, std::chrono::steady_clock::time_point start) {
  rusage usage;
  getrusage(RUSAGE_SELF, &usage);
  double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  // Linux gives the peak resident set size in KiB.
  std::fprintf(stderr, "cover_check: %s at %.1f s, peak RSS %.2f GiB\n", stage, seconds,
               static_cast<double>(usage.ru_maxrss) / 1048576.0);
}

}  // namespace

int main(int argc, char** argv) {
  size_t k = 23, threads = static_cast<size_t>(omp_get_max_threads()), examples = 5;
  for (int option; (option = getopt(argc, argv, "k:t:e:h")) != -1;) {
    // Asking for the usage text is not an error, so it goes to stdout and
    // leaves with success. Every other path prints it to stderr and fails.
    if (option == 'h') {
      std::fputs(USAGE, stdout);
      return 0;
    }
    size_t* value = (option == 'k') ? &k : (option == 't') ? &threads : (option == 'e') ? &examples : nullptr;
    // A window must fit in 63 bits as a base-5 number, so K is at most MAX_K.
    if (value == nullptr || !parse_count(optarg, *value) || k < 1 || k > WindowCodec::MAX_K || threads < 1) {
      if (value != nullptr) { std::fprintf(stderr, "cover_check: bad value '%s' for -%c\n", optarg, option); }
      std::fputs(USAGE, stderr);
      return 2;
    }
  }
  if (argc - optind < 2) {
    std::fputs(USAGE, stderr);
    return 2;
  }
  // The largest allocations happen inside the parallel regions, where an
  // exception reaches std::terminate rather than the catch below, and the
  // default handler aborts. Say what went wrong and leave with the status the
  // usage text promises for a run that could not finish.
  std::set_terminate([]() {
    const char* what = "terminated";
    if (std::exception_ptr pending = std::current_exception()) {
      try {
        std::rethrow_exception(pending);
      } catch (const std::exception& error) {
        what = error.what();
      } catch (...) {
      }
    }
    std::fprintf(stderr, "cover_check: %s\n", what);
    std::_Exit(2);
  });
  omp_set_num_threads(static_cast<int>(threads));
  std::fprintf(stderr, "cover_check: K=%zu, threads=%zu\n", k, threads);
  for (int i = optind + 1; i < argc; i++) {
    std::fprintf(stderr, "cover_check: cover file %s\n", argv[i]);
  }
  WindowCodec codec(k);
  auto start = std::chrono::steady_clock::now();
  try {
    WindowSet haplotypes = haplotype_windows(argv[optind], codec, threads);
    log_progress("read the haplotype windows", start);
    WindowSet cover = cover_windows(std::vector<std::string>(argv + optind + 1, argv + argc), codec, threads);
    log_progress("read the cover windows", start);
    int status = report(haplotypes, cover, codec, examples);
    log_progress("compared them", start);
    return status;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "cover_check: %s\n", error.what());
    return 2;
  }
}
