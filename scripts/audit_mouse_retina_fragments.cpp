// Exact streaming summaries of the deposited, unlabelled whole-retina fragment files.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <zlib.h>

using Count = std::uint64_t;

struct Locus {
    std::string id;
    int start, end;
    std::vector<std::pair<int, int>> blocks;
    Count overlap = 0, cuts = 0;
    std::unordered_set<std::string> barcodes;
};

struct Chromosome {
    std::vector<int> tss;
    std::vector<std::pair<int, int>> peaks;
    std::vector<Count> bins;
    std::vector<Locus> loci;
    std::size_t peak_cursor = 0;
    int previous_start = -1;
    int previous_end = -1;
    bool autosomal = false;
};

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "Usage: audit_mouse_retina_fragments reference.tsv fragments.bed.gz output_prefix\n";
        return 2;
    }
    std::unordered_map<std::string, Chromosome> chromosomes;
    std::ifstream reference(argv[1]);
    if (!reference) throw std::runtime_error("Cannot open the reference file");
    std::string type, chrom, label;
    int a, b;
    while (reference >> type >> chrom >> a >> b >> label) {
        Chromosome &record = chromosomes[chrom];
        if (type == "chrom") {
            record.bins.resize((a+9999)/10000);
            record.autosomal = b;
        } else if (type == "tss") {
            record.tss.push_back(a);
        } else if (type == "peak") {
            record.peaks.emplace_back(a, b);
        } else if (type == "locus") {
            record.loci.push_back(Locus{label, a, b, {}, 0, 0, {}});
        } else if (type == "block") {
            auto locus = std::find_if(record.loci.begin(), record.loci.end(),
                                      [&](const Locus &item) { return item.id == label; });
            if (locus == record.loci.end()) throw std::runtime_error("Missing candidate locus");
            locus->blocks.emplace_back(a, b);
        }
    }
    gzFile input = gzopen(argv[2], "rb");
    if (!input) throw std::runtime_error("Cannot open fragment file");
    gzbuffer(input, 1 << 20);
    char line[1024];
    std::unordered_map<std::string, Count> depth;
    std::unordered_set<std::string> same_coordinate;
    Count total = 0, multiplicity = 0, mito = 0, autosomal = 0, canonical = 0;
    Count wt_overlaps = 0, coordinate_barcode_repeats = 0;
    Count tss_center = 0, tss_flanks = 0;
    const char *excluded_chrom = std::getenv("AUDIT_SKIP_CHROM");
    std::string active_chrom;
    Chromosome *active = nullptr;
    while (gzgets(input, line, sizeof(line))) {
        char *column = std::strchr(line, '\t');
        if (!column) throw std::runtime_error("Invalid chromosome column");
        *column++ = '\0';
        if (active_chrom != line) {
            active_chrom = line;
            auto found = chromosomes.find(active_chrom);
            active = found == chromosomes.end() ? nullptr : &found->second;
            same_coordinate.clear();
        }
        if (excluded_chrom && active_chrom == excluded_chrom) continue;
        char *next;
        const int start = std::strtol(column, &next, 10);
        const int end = std::strtol(next+1, &next, 10);
        column = next+1;
        next = std::strchr(column, '\t');
        if (!next) throw std::runtime_error("Invalid barcode column");
        *next++ = '\0';
        const std::string barcode(column);
        const int duplicates = std::strtol(next, nullptr, 10);
        if (start < 0 || end <= start || duplicates <= 0 || barcode.empty())
            throw std::runtime_error("Invalid fragment record");
        ++total;
        multiplicity += duplicates;
        ++depth[barcode];
        if (active_chrom == "chrM" || active_chrom == "MT") ++mito;
        if (!active || active->bins.empty()) continue;
        ++canonical;
        if (active->previous_start == start && active->previous_end == end) {
            if (!same_coordinate.insert(barcode).second) ++coordinate_barcode_repeats;
        } else {
            if (start < active->previous_start) throw std::runtime_error("Unsorted fragment file");
            active->previous_start = start;
            active->previous_end = end;
            same_coordinate.clear();
            same_coordinate.insert(barcode);
        }
        for (auto &locus : active->loci) {
            if (end <= locus.start || start >= locus.end) continue;
            const auto intersects = [&](const auto &block) {
                return start < block.second && end > block.first;
            };
            if (std::any_of(locus.blocks.begin(), locus.blocks.end(), intersects)) {
                ++locus.overlap;
                locus.barcodes.insert(barcode);
            }
            for (int position : {start, end-1}) {
                const auto contains = [&](const auto &block) {
                    return position >= block.first && position < block.second;
                };
                if (std::any_of(locus.blocks.begin(), locus.blocks.end(), contains)) ++locus.cuts;
            }
        }
        if (!active->autosomal) continue;
        ++autosomal;
        const int bin = (start+(end-start)/2)/10000;
        if (bin >= static_cast<int>(active->bins.size()))
            throw std::runtime_error("Fragment lies outside assembly");
        ++active->bins[bin];
        while (active->peak_cursor < active->peaks.size() &&
               active->peaks[active->peak_cursor].second <= start)
            ++active->peak_cursor;
        if (active->peak_cursor < active->peaks.size() &&
            active->peaks[active->peak_cursor].first < end)
            ++wt_overlaps;
        for (int position : {start, end-1}) {
            auto nearest = std::lower_bound(active->tss.begin(), active->tss.end(), position);
            int distance = std::numeric_limits<int>::max();
            if (nearest != active->tss.end()) distance = *nearest-position;
            if (nearest != active->tss.begin()) distance = std::min(distance, position-*std::prev(nearest));
            if (distance <= 100) ++tss_center;
            if (distance >= 1900 && distance <= 2000) ++tss_flanks;
        }
    }
    int gz_status;
    gzerror(input, &gz_status);
    if (gz_status != Z_OK || !gzeof(input) || gzclose(input) != Z_OK)
        throw std::runtime_error("Incomplete or invalid compressed input");
    const std::string prefix(argv[3]);
    std::ofstream metrics(prefix + ".metrics.tsv");
    metrics << "all_fragment_rows\t" << total << "\ncolumn5_sum\t" << multiplicity
            << "\nmitochondrial_rows\t" << mito << "\ncanonical_chr1_to19_X_rows\t" << canonical
            << "\nautosomal_rows\t" << autosomal << "\nautosomal_wt_mg_peak_overlap_rows\t" << wt_overlaps
            << "\nautosomal_tss_center_cuts\t" << tss_center
            << "\nautosomal_tss_flank_cuts\t" << tss_flanks
            << "\nadjacent_coordinate_barcode_repeat_rows_canonical\t" << coordinate_barcode_repeats
            << "\nunique_deposited_barcodes\t" << depth.size() << "\n";
    std::unordered_map<Count, Count> histogram;
    for (const auto &[barcode, count] : depth) ++histogram[count];
    std::vector<std::pair<Count, Count>> counts(histogram.begin(), histogram.end());
    std::sort(counts.begin(), counts.end());
    std::ofstream hist(prefix + ".barcode_depth.tsv");
    for (const auto &[rows, number] : counts) hist << rows << '\t' << number << '\n';
    std::ofstream genome(prefix + ".bins.tsv");
    std::ofstream loci(prefix + ".loci.tsv");
    for (const auto &[name, record] : chromosomes) {
        if (record.autosomal)
            for (std::size_t i = 0; i < record.bins.size(); ++i)
                genome << name << '\t' << 10000*i << '\t' << record.bins[i] << '\n';
        for (const auto &locus : record.loci)
            loci << locus.id << '\t' << locus.overlap << '\t' << locus.cuts << '\t'
                 << locus.barcodes.size() << '\n';
    }
}
