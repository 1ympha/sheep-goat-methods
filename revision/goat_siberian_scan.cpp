#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <fcntl.h>
#include <unistd.h>
#include <htslib/tbx.h>
#include <zlib.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" int hfile_set_blksize(hFILE*, size_t);

namespace fs = std::filesystem;

constexpr int step = 25000, win = 50000, block = 5000000;
constexpr int sib = 3;
constexpr std::array<const char*, 7> groups{
    "Domestic", "Bezoar", "Alpine_ibex", "Siberian_ibex", "Iberian_ibex", "Nubian_ibex", "Markhor"
};
constexpr std::array<const char*, 3> scenarios{"original_control", "siberian_subset", "without_siberian"};

struct Ancestral { int pos; char ref, alt, state; };
struct Counts { int ac = 0, an = 0; };
struct Accumulator {
    double num = 0, den = 0, fd_den = 0, abba = 0, baba = 0;
    long sites = 0;
    void add(double a, double b, double f) {
        num += a - b;
        den += a + b;
        fd_den += f;
        abba += a;
        baba += b;
        ++sites;
    }
};
struct Bin {
    std::vector<Accumulator> windows;
    std::vector<Accumulator> blocks;
};

int group_index(const std::string& name) {
    auto iter = std::find(groups.begin(), groups.end(), name);
    if (iter == groups.end()) throw std::runtime_error("unknown group " + name);
    return int(iter - groups.begin());
}

std::vector<Ancestral> load_ancestral(const fs::path& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("could not open " + path.string());
    std::vector<Ancestral> out;
    Ancestral row;
    while (in >> row.pos >> row.ref >> row.alt >> row.state) {
        if (row.state == row.ref || row.state == row.alt) out.push_back(row);
    }
    if (!in.eof() || out.empty() || !std::is_sorted(out.begin(), out.end(),
        [](const auto& a, const auto& b) { return a.pos < b.pos; })) {
        throw std::runtime_error("unexpected ancestral table " + path.string());
    }
    return out;
}

// GT is the first field in this VCF. Half-missing calls contribute their called allele.
Counts genotype(const char* start, const char* end) {
    Counts out;
    for (auto it = start; it < end && *it != ':'; ++it) {
        if (*it == '0' || *it == '1') {
            out.ac += *it == '1';
            ++out.an;
        } else if (*it != '.' && *it != '/' && *it != '|') {
            throw std::runtime_error("unexpected allele in a biallelic record");
        }
    }
    return out;
}

int run(const fs::path& root, const fs::path& out, const std::string& subset_file, int first, int last, int threads) {
    const fs::path vcf = root / "goat.expanded.vcf.gz";
    const auto old = root / "population/goat_introgression";
    std::map<std::string, int> membership;
    std::ifstream mapping(old / "sample_to_population.tsv");
    std::string id, name;
    std::array<int, 7> sizes{}, min_an{};
    while (mapping >> id >> name) {
        int g = group_index(name);
        if (!membership.emplace(id, g).second) throw std::runtime_error("duplicate sample");
        ++sizes[g];
    }
    for (int g = 0; g < 7; ++g) {
        if (!sizes[g]) throw std::runtime_error("empty population");
        min_an[g] = (8 * sizes[g] + 4) / 5;
    }
    std::ifstream subset(subset_file);
    std::vector<std::string> retained_ids;
    while (subset >> id) {
        if (membership.at(id) != sib || std::find(retained_ids.begin(), retained_ids.end(), id) != retained_ids.end())
            throw std::runtime_error("invalid or duplicate subset ID");
        retained_ids.push_back(id);
    }
    if (!subset.eof() || retained_ids.empty()) throw std::runtime_error("missing or empty subset list");
    int subset_min_an = (8 * int(retained_ids.size()) + 4) / 5;
    for (int chrom = first; chrom <= last; ++chrom) {
        const auto target = out / ("chr" + std::to_string(chrom) + ".tsv.gz");
        if (fs::is_regular_file(target)) {
            std::cout << "chr" << chrom << " checkpoint exists" << std::endl;
            continue;
        }
        const auto ancestry = load_ancestral(old / "ancestral_by_chr" / ("chr" + std::to_string(chrom) + ".tsv"));
        auto aa = ancestry.begin();
        std::array<std::array<Bin, 7>, 3> bins;
        for (auto& scenario : bins) {
            for (int g = 2; g < 7; ++g) {
                scenario[g].windows.resize((ancestry.back().pos - 1) / step + 1);
                scenario[g].blocks.resize((ancestry.back().pos - 1) / block + 1);
            }
        }
        const int descriptor = open(vcf.c_str(), O_RDONLY);
        if (descriptor < 0) throw std::runtime_error("could not open VCF for reading");
        posix_fadvise(descriptor, 0, 0, POSIX_FADV_SEQUENTIAL);
        auto* buffered = hdopen(descriptor, "r");
        if (!buffered || hfile_set_blksize(buffered, 16 << 20) != 0) {
            throw std::runtime_error("could not configure VCF read buffer");
        }
        auto* reader = bgzf_hopen(buffered, "r");
        auto* idx = tbx_index_load(vcf.c_str());
        if (!reader || !idx || (threads > 1 && bgzf_mt(reader, threads, 64) != 0)) {
            throw std::runtime_error("could not start indexed BGZF reader");
        }
        kstring_t raw{0,0,nullptr};
        ssize_t size = 0;
        std::vector<int> column_groups;
        std::vector<bool> retained_siberian;
        while ((size = bgzf_getline(reader, '\n', &raw)) >= 0) {
            if (size < 7 || std::strncmp(raw.s, "#CHROM\t", 7) != 0) continue;
            std::stringstream header(std::string(raw.s, size));
            for (int column = 0; std::getline(header, id, '\t'); ++column) {
                if (column < 9) continue;
                auto match = membership.find(id);
                column_groups.push_back(match == membership.end() ? -1 : match->second);
                retained_siberian.push_back(std::find(retained_ids.begin(), retained_ids.end(), id) != retained_ids.end());
            }
            break;
        }
        if (std::count_if(column_groups.begin(), column_groups.end(),
            [](int g) { return g >= 0; }) != long(membership.size()) ||
            std::count(retained_siberian.begin(), retained_siberian.end(), true) != long(retained_ids.size())) {
            throw std::runtime_error("VCF header does not match sample manifest");
        }
        int header_last = int(column_groups.size()) - 1;
        while (column_groups[header_last] < 0) --header_last;
        const auto tid = tbx_name2id(idx, std::to_string(chrom).c_str());
        const auto* cutoff = std::getenv("R7_MAX_POS");
        const auto limit = cutoff ? std::stoi(cutoff) : ancestry.back().pos;
        auto* iter = tbx_itr_queryi(idx, tid, 0, limit);
        if (!iter) throw std::runtime_error("could not create VCF iterator");
        long matched = 0;
        long n_records = 0;
        std::array<long, 3> eligible{};
        std::cout << "chr" << chrom << " scanning" << std::endl;
        while ((size = tbx_bgzf_itr_next(reader, idx, iter, &raw)) >= 0) {
            ++n_records;
            if (n_records % 500000 == 0) std::cout << "chr" << chrom << " records=" << n_records << std::endl;
            const char* end = raw.s + raw.l;
            const char* start = raw.s;
            std::array<const char*, 9> fields{};
            for (auto& field : fields) {
                field = start;
                const auto* tab = static_cast<const char*>(std::memchr(start, '\t', end - start));
                if (!tab) throw std::runtime_error("incomplete VCF record");
                start = tab + 1;
            }
            int pos;
            if (std::from_chars(fields[1], fields[2]-1, pos).ec != std::errc{}) {
                throw std::runtime_error("invalid position");
            }
            while (aa != ancestry.end() && aa->pos < pos) ++aa;
            if (aa == ancestry.end()) continue;
            if (aa->pos != pos || fields[4]-fields[3] != 2 || fields[5]-fields[4] != 2 ||
                *fields[3] != aa->ref || *fields[4] != aa->alt) continue;
            if (std::strncmp(fields[8], "GT", 2) != 0 || (fields[8][2] != ':' && fields[8][2] != '\t')) {
                throw std::runtime_error("GT must be first at an ancestral-matched site");
            }
            ++matched;
            std::array<Counts, 7> counts{};
            Counts s3;
            for (int column = 0; column <= header_last; ++column) {
                const auto* tab = static_cast<const char*>(std::memchr(start, '\t', end-start));
                const auto* stop = tab ? tab : end;
                const int group = column_groups[column];
                if (group >= 0) {
                    const auto gt = genotype(start, stop);
                    counts[group].ac += gt.ac;
                    counts[group].an += gt.an;
                    if (retained_siberian[column]) {
                        s3.ac += gt.ac;
                        s3.an += gt.an;
                    }
                }
                if (!tab) {
                    if (column != header_last) throw std::runtime_error("VCF has too few samples");
                    break;
                }
                start = tab + 1;
            }
            bool pass_shared = true;
            std::array<double, 7> freq{};
            const bool ref_ancestral = aa->state == aa->ref;
            auto derived = [ref_ancestral](const Counts& c) {
                const double alt = double(c.ac) / c.an;
                return ref_ancestral ? alt : 1 - alt;
            };
            for (int g = 0; g < 7; ++g) {
                if (g != sib && counts[g].an < min_an[g]) { pass_shared = false; break; }
                if (counts[g].an > 0) freq[g] = derived(counts[g]);
            }
            if (!pass_shared) continue;
            const std::array<bool, 3> keep{counts[sib].an >= min_an[sib], s3.an >= subset_min_an, true};
            const double p1 = freq[1], p2 = freq[0];
            const int w = (pos-1) / step, b = (pos-1) / block;
            for (int s = 0; s < 3; ++s) {
                if (!keep[s]) continue;
                ++eligible[s];
                for (int g = 2; g < 7; ++g) {
                    if (s == 2 && g == sib) continue;
                    const double p3 = s == 1 && g == sib ? derived(s3) : freq[g];
                    const double abba = (1-p1)*p2*p3, baba = p1*(1-p2)*p3;
                    const double donor = std::max(p2, p3);
                    const double fd_den = (1-p1)*donor*donor - p1*(1-donor)*donor;
                    auto& bin = bins[s][g];
                    bin.blocks[b].add(abba, baba, fd_den);
                    bin.windows[w].add(abba, baba, fd_den);
                    if (w) bin.windows[w-1].add(abba, baba, fd_den);
                }
            }
        }
        std::free(raw.s);
        tbx_itr_destroy(iter);
        tbx_destroy(idx);
        if (bgzf_close(reader) != 0 || size < -1) throw std::runtime_error("BGZF read failed");
        const auto temporary = target.string() + ".part." + std::to_string(getpid());
        gzFile stream = gzopen(temporary.c_str(), "wb1");
        if (!stream) throw std::runtime_error("could not create checkpoint");
        for (int s = 0; s < 3; ++s) {
            for (int g = 2; g < 7; ++g) {
                const auto& bin = bins[s][g];
                auto dump = [&](const auto& values, char type) {
                    for (size_t i = 0; i < values.size(); ++i) {
                        const auto& v = values[i];
                        if (v.sites && gzprintf(stream, "%s\t%s\t%c\t%zu\t%ld\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
                            scenarios[s], groups[g], type, i, v.sites, v.num, v.den, v.fd_den, v.abba, v.baba) <= 0) {
                            throw std::runtime_error("checkpoint write failed");
                        }
                    }
                };
                dump(bin.blocks, 'b');
                dump(bin.windows, 'w');
            }
        }
        if (gzclose(stream) != Z_OK) throw std::runtime_error("could not close checkpoint");
        fs::rename(temporary, target);
        std::cout << "chr" << chrom << " matched=" << matched << " eligible_original=" << eligible[0]
                  << " eligible_subset=" << eligible[1] << " eligible_excluded=" << eligible[2] << std::endl;
    }
    return 0;
}

int main(int argc, char** argv) {
    try {
        if (argc != 7) throw std::runtime_error("usage: scan PROJECT CHECKPOINTS RETAINED_IDS_FILE FIRST_CHR LAST_CHR BGZF_THREADS");
        return run(argv[1], argv[2], argv[3], std::stoi(argv[4]), std::stoi(argv[5]), std::stoi(argv[6]));
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }
}
