#pragma once

// Codon phases of the columns of the fixed nucleotide profiles, and the
// translation of the marker alignment that follows from them.
//
// Reference CDS FASTAs are already in coding orientation. Phases are counted in
// that orientation BEFORE removing alignment gaps and HMM insert columns. A
// profile column is mappable only when all observed reference phases agree and
// at least two complete reference CDSs support it. No taxonomy, tree, variable-
// site filter, or target score is used. Conflicting columns remain unassigned.
//
// These masks describe reference CDS coordinates; they do not certify that an
// arbitrary query sequence is free of frameshifts or alignment errors.
#include "json.h"
#include "sha256.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rabbit_tree { namespace marker {

inline std::string upper(std::string text) {
    for (char& c : text) c = char(std::toupper(static_cast<unsigned char>(c)));
    return text;
}

inline std::vector<std::string> words(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream stream(line);
    for (std::string word; stream >> word;) out.push_back(word);
    return out;
}

// FASTA records: the first word of every header and the joined sequence lines.
inline void read_fasta(const std::string& path, std::vector<std::string>& names, std::vector<std::string>& rows) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    names.clear(); rows.clear();
    for (std::string line; std::getline(input, line);) {
        size_t begin = 0, end = line.size();
        while (begin < end && std::isspace(static_cast<unsigned char>(line[begin]))) ++begin;
        while (end > begin && std::isspace(static_cast<unsigned char>(line[end - 1]))) --end;
        if (begin == end) continue;
        if (line[begin] == '>') {
            const auto name = words(line.substr(begin + 1, end - begin - 1));
            if (name.empty()) throw std::runtime_error("Empty FASTA identifier in " + path);
            names.push_back(name[0]); rows.emplace_back();
        } else if (rows.empty()) throw std::runtime_error("Sequence before FASTA identifier in " + path);
        else rows.back().append(line, begin, end - begin);
    }
}

// Zero-based genomic coordinates in CDS 5'-to-3' order. Only complete
// ranges, join, and complement are supported. In particular,
// uncertain/partial locations must not silently supply a phase.
inline std::vector<long> cds_coordinates(std::string location) {
    location.erase(std::remove(location.begin(), location.end(), ' '), location.end());
    auto wrapped = [&](const char* opening) {
        const size_t n = std::char_traits<char>::length(opening);
        return location.size() > n && location.compare(0, n, opening) == 0 && location.back() == ')';
    };
    if (wrapped("complement(")) {
        auto inner = cds_coordinates(location.substr(11, location.size() - 12));
        std::reverse(inner.begin(), inner.end());
        return inner;
    }
    if (wrapped("join(")) {
        const std::string inner = location.substr(5, location.size() - 6);
        std::vector<long> answer;
        size_t begin = 0; int depth = 0;
        auto piece = [&](size_t from, size_t to) {
            const auto part = cds_coordinates(inner.substr(from, to - from));
            answer.insert(answer.end(), part.begin(), part.end());
        };
        for (size_t i = 0; i < inner.size(); ++i) {
            depth += (inner[i] == '(') - (inner[i] == ')');
            if (depth < 0) throw std::invalid_argument("Unbalanced CDS location");
            if (inner[i] == ',' && depth == 0) { piece(begin, i); begin = i + 1; }
        }
        if (depth) throw std::invalid_argument("Unbalanced CDS location");
        piece(begin, inner.size());
        if (std::set<long>(answer.begin(), answer.end()).size() != answer.size()) throw std::invalid_argument("Overlapping CDS segments");
        return answer;
    }
    // digits..digits
    const size_t dots = location.find("..");
    auto digits = [](const std::string& s) { return !s.empty() && s.size() <= 15 && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c); }); };
    if (dots == std::string::npos || !digits(location.substr(0, dots)) || !digits(location.substr(dots + 2)))
        throw std::invalid_argument("Unsupported or partial CDS location: " + location);
    const long start = std::stol(location.substr(0, dots)), end = std::stol(location.substr(dots + 2));
    if (start < 1 || end < start) throw std::invalid_argument("Invalid CDS interval");
    std::vector<long> answer;
    for (long at = start - 1; at < end; ++at) answer.push_back(at);
    return answer;
}

// The [key=value] fields of a CDS FASTA header; of a repeated key the last.
inline std::map<std::string, std::string> header_fields(const std::string& header) {
    std::map<std::string, std::string> fields;
    for (size_t p = 0; p < header.size();) {
        if (header[p] != '[') { ++p; continue; }
        size_t q = p + 1;
        while (q < header.size() && header[q] != '=' && header[q] != ']') ++q;
        if (q == p + 1 || q >= header.size() || header[q] != '=') { ++p; continue; }
        const size_t r = header.find(']', q + 1);
        if (r == std::string::npos) { ++p; continue; }
        fields[header.substr(p + 1, q - p - 1)] = header.substr(q + 1, r - q - 1);
        p = r + 1;
    }
    return fields;
}

// The genomic coordinates of a complete, unambiguous CDS given in coding orientation.
inline std::vector<long> validate_cds(const std::string& header, const std::string& given) {
    const auto fields = header_fields(header);
    auto value = [&](const char* key, const char* otherwise) { auto it = fields.find(key); return it == fields.end() ? std::string(otherwise) : it->second; };
    if (value("gbkey", "") != "CDS" || value("codon_start", "1") != "1") throw std::invalid_argument("Complete CDS with codon_start=1 required");
    for (const char* key : {"partial", "pseudo", "exception", "transl_except", "ribosomal_slippage"}) {
        auto it = fields.find(key);
        if (it == fields.end()) continue;
        std::string lower = it->second;
        for (char& c : lower) c = char(std::tolower(static_cast<unsigned char>(c)));
        if (lower != "false" && lower != "no" && lower != "0") throw std::invalid_argument(std::string("Unsupported CDS qualifier: ") + key);
    }
    const std::string sequence = upper(given);
    if (sequence.empty() || sequence.find_first_not_of("ACGT") != std::string::npos || sequence.size() % 3)
        throw std::invalid_argument("Complete unambiguous triplet-length CDS required");
    auto coordinates = cds_coordinates(value("location", ""));
    if (coordinates.size() != sequence.size()) throw std::invalid_argument("CDS annotation length differs from reference sequence");
    return coordinates;
}

// HMMER3 DNA state -> original reference MSA column (zero-based).
inline std::vector<long> hmm_map(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    std::map<std::string, std::string> headers;
    std::vector<long> columns;
    bool in_model = false;
    auto number = [](const std::string& s) { return !s.empty() && s.size() <= 15 && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c); }); };
    for (std::string line; std::getline(input, line);) {
        const auto fields = words(line);
        if (fields.empty()) continue;
        if (fields[0] == "HMM") {
            if (fields.size() != 5 || fields[1] != "A" || fields[2] != "C" || fields[3] != "G" || fields[4] != "T") throw std::invalid_argument("DNA HMM alphabet required");
            in_model = true;
        } else if (!in_model && fields.size() >= 2) headers[fields[0]] = fields[1];
        else if (in_model && number(fields[0])) {
            // State index, four DNA emission scores, original MSA map index,
            // then consensus/RF/MM/CS annotations in HMMER3/f.
            if (fields.size() != 10 || std::stol(fields[0]) != long(columns.size()) + 1 || !number(fields[5]))
                throw std::invalid_argument("Malformed HMMER3 DNA match-state row");
            columns.push_back(std::stol(fields[5]) - 1);
        }
    }
    if (headers["MAP"] != "yes" || headers["ALPH"] != "DNA") throw std::invalid_argument("DNA HMM with original alignment MAP required");
    if (columns.empty() || !number(headers["LENG"]) || long(columns.size()) != std::stol(headers["LENG"])) throw std::invalid_argument("HMM length/map mismatch");
    if (columns[0] < 0) throw std::invalid_argument("HMM map must be strictly increasing");
    for (size_t i = 1; i < columns.size(); ++i) if (columns[i] <= columns[i - 1]) throw std::invalid_argument("HMM map must be strictly increasing");
    return columns;
}

// Codon position (1..3) of every aligned residue of a CDS; 0 at gaps.
inline std::vector<uint8_t> aligned_phases(const std::string& aligned_given, const std::string& reference_given) {
    const std::string aligned = upper(aligned_given), reference = upper(reference_given);
    std::string bases;
    for (char c : aligned) if (c != '-' && c != '.') bases.push_back(c);
    if (bases != reference) throw std::invalid_argument("Reference MSA changed the oriented CDS sequence");
    std::vector<uint8_t> phase(aligned.size(), 0);
    size_t pos = 0;
    for (size_t j = 0; j < aligned.size(); ++j)
        if (aligned[j] != '-' && aligned[j] != '.') { phase[j] = uint8_t(pos % 3 + 1); ++pos; }
    return phase;
}

// The phase all references agree on, where at least `minimum_references`
// have one; 0 elsewhere. `votes` receives the references per phase.
inline std::vector<uint8_t> unanimous_phases(const std::vector<std::vector<uint8_t>>& rows, std::vector<std::array<uint32_t, 3>>* votes_out = nullptr,
                                             size_t minimum_references = 2) {
    if (rows.empty() || minimum_references < 2) throw std::invalid_argument("Phase rows 0..3 and at least two references required");
    const size_t width = rows[0].size();
    std::vector<std::array<uint32_t, 3>> votes(width, std::array<uint32_t, 3>{{0, 0, 0}});
    for (const auto& row : rows) {
        if (row.size() != width) throw std::invalid_argument("Phase rows 0..3 and at least two references required");
        for (size_t j = 0; j < width; ++j) {
            if (row[j] > 3) throw std::invalid_argument("Phase rows 0..3 and at least two references required");
            if (row[j]) ++votes[j][size_t(row[j] - 1)];
        }
    }
    std::vector<uint8_t> phase(width, 0);
    for (size_t j = 0; j < width; ++j) {
        const auto& v = votes[j];
        const int voted = (v[0] > 0) + (v[1] > 0) + (v[2] > 0);
        if (voted == 1 && size_t(v[0]) + v[1] + v[2] >= minimum_references) phase[j] = uint8_t(v[0] ? 1 : v[1] ? 2 : 3);
    }
    if (votes_out) *votes_out = std::move(votes);
    return phase;
}

struct PhaseMarker {
    std::string gene;
    size_t start = 0, stop = 0, references = 0, reverse_reference_cds = 0, mappable = 0, phase12 = 0, phase3 = 0, conflicting = 0,
           insufficient_reference_support = 0;
};

struct LibraryPhases {
    std::vector<uint8_t> phase;        // of every profile column, markers concatenated in library order
    std::vector<PhaseMarker> markers;
};

// Phases of the bundled profiles, derived from the reference CDSs, their
// alignments and the profiles; each of those files must be as recorded.
inline LibraryPhases library_phases(const std::string& library) {
    const json::Value profiles = json::parse(json::read_file(library + "/profiles.json"));
    const json::Value references = json::parse(json::read_file(library + "/references.json"));
    struct Record { std::string header; long length; };
    std::map<std::pair<std::string, std::string>, Record> metadata;
    for (const auto& reference : references.at("references").items()) {
        const json::Value* selected = reference.find("selected");
        if (!selected) continue;
        for (const auto& member : selected->members())
            metadata[{reference.at("accession").text(), member.first}] = {member.second.at("header").text(), long(member.second.at("length").integer())};
    }
    LibraryPhases out;
    for (const auto& profile : profiles.at("profiles").items()) {
        const std::string gene = profile.at("gene").text();
        const std::string raw = library + "/reference_dna/" + gene + ".fna", alignment = library + "/alignments/" + gene + ".afa",
                          model = library + "/profiles/" + gene + ".hmm";
        for (const auto& source : {std::make_pair(raw, "reference_fasta_sha256"), std::make_pair(alignment, "alignment_sha256"), std::make_pair(model, "hmm_sha256")})
            if (sha256(json::read_file(source.first)) != profile.at(source.second).text()) throw std::runtime_error("Changed library source: " + source.first);
        std::vector<std::string> ids, sequences, aligned_ids, aligned;
        read_fasta(raw, ids, sequences);
        std::map<std::string, std::string> sources;
        for (size_t i = 0; i < ids.size(); ++i) sources[ids[i]] = sequences[i];
        read_fasta(alignment, aligned_ids, aligned);
        bool same_width = !aligned.empty();
        for (const auto& row : aligned) same_width = same_width && row.size() == aligned[0].size();
        if (std::set<std::string>(ids.begin(), ids.end()) != std::set<std::string>(aligned_ids.begin(), aligned_ids.end()) || !same_width)
            throw std::runtime_error("Reference alignment membership/width mismatch");
        const auto mapping = hmm_map(model);
        if (long(mapping.size()) != profile.at("columns").integer() || mapping.back() >= long(aligned[0].size()))
            throw std::runtime_error("Profile columns do not match original reference alignment");
        std::vector<std::vector<uint8_t>> rows;
        PhaseMarker marker;
        for (size_t i = 0; i < aligned_ids.size(); ++i) {
            const auto found = metadata.find({aligned_ids[i], gene});
            if (found == metadata.end()) throw std::runtime_error("No provenance of reference " + aligned_ids[i] + " of " + gene);
            const auto coordinates = validate_cds(found->second.header, sources.at(aligned_ids[i]));
            if (long(coordinates.size()) != found->second.length) throw std::runtime_error("Reference CDS provenance length mismatch");
            marker.reverse_reference_cds += coordinates.front() > coordinates.back();
            const auto all = aligned_phases(aligned[i], sources.at(aligned_ids[i]));
            std::vector<uint8_t> row(mapping.size());
            for (size_t k = 0; k < mapping.size(); ++k) row[k] = all[size_t(mapping[k])];
            rows.push_back(std::move(row));
        }
        std::vector<std::array<uint32_t, 3>> votes;
        const auto phase = unanimous_phases(rows, &votes);
        marker.gene = gene; marker.start = out.phase.size(); marker.stop = marker.start + phase.size(); marker.references = rows.size();
        for (size_t j = 0; j < phase.size(); ++j) {
            marker.mappable += phase[j] > 0; marker.phase12 += phase[j] == 1 || phase[j] == 2; marker.phase3 += phase[j] == 3;
            marker.conflicting += (votes[j][0] > 0) + (votes[j][1] > 0) + (votes[j][2] > 0) > 1;
            marker.insufficient_reference_support += votes[j][0] + votes[j][1] + votes[j][2] < 2;
        }
        out.markers.push_back(marker);
        out.phase.insert(out.phase.end(), phase.begin(), phase.end());
    }
    return out;
}

// The columns of reliable first and second codon positions, in upper case.
// Accepted columns are filtered; no uncertain phase is assigned and no
// missing base filled in. `mask` receives which columns were kept.
inline std::vector<std::string> select_codon_columns(const std::vector<std::string>& sequences, const std::vector<uint8_t>& phase,
                                                     std::vector<uint8_t>& mask) {
    if (sequences.empty() || std::any_of(phase.begin(), phase.end(), [](uint8_t p) { return p > 3; }))
        throw std::invalid_argument("Nonempty sequence rows and valid phase vector required");
    mask.assign(phase.size(), 0);
    size_t kept = 0;
    for (size_t j = 0; j < phase.size(); ++j) { mask[j] = phase[j] == 1 || phase[j] == 2; kept += mask[j]; }
    if (!kept) throw std::invalid_argument("Profile/sequence width mismatch or empty selected columns");
    std::vector<std::string> selected(sequences.size());
    for (size_t i = 0; i < sequences.size(); ++i) {
        const auto& row = sequences[i];
        if (row.size() != phase.size() || std::any_of(row.begin(), row.end(), [](char c) { return static_cast<unsigned char>(c) > 127; }))
            throw std::invalid_argument("Profile/sequence width mismatch or empty selected columns");
        auto& out = selected[i];
        out.reserve(kept);
        bool evidence = false;
        for (size_t j = 0; j < row.size(); ++j) {
            if (!mask[j]) continue;
            const char c = char(std::toupper(static_cast<unsigned char>(row[j])));
            evidence = evidence || c == 'A' || c == 'C' || c == 'G' || c == 'T';
            out.push_back(c);
        }
        if (!evidence) throw std::invalid_argument("Phase selection leaves a sample without DNA evidence; refusing to drop it");
    }
    return selected;
}

struct Translation { size_t taxa = 0, codons = 0; double missing_fraction = 0; };

// Amino acids of the codon-phased marker alignment. A codon is three columns
// in a row of which `mask` marks the first two and not the third. A codon
// with a gap, an ambiguity code or a stop becomes '-'.
inline Translation translate(const std::vector<std::string>& names, const std::vector<std::string>& rows, const std::vector<uint8_t>& mask,
                             std::vector<std::string>& protein) {
    if (names.size() != rows.size() || rows.empty()) throw std::invalid_argument("Marker alignment and phase mask have different column counts");
    for (const auto& row : rows) if (row.size() != mask.size()) throw std::invalid_argument("Marker alignment and phase mask have different column counts");
    std::vector<size_t> start;
    for (size_t i = 0; i + 2 < mask.size(); ++i) if (mask[i] && mask[i + 1] && !mask[i + 2]) start.push_back(i);
    if (start.empty()) throw std::invalid_argument("The phase mask contains no complete codon");
    static const char amino[] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";  // TCAG order
    static const int order[4] = {2, 1, 3, 0};  // of A, C, G, T in that order
    char table[65];
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) for (int k = 0; k < 4; ++k) {
        const char a = amino[16 * order[i] + 4 * order[j] + order[k]];
        table[16 * i + 4 * j + k] = a == '*' ? '-' : a;
    }
    table[64] = '-';
    uint8_t code[256];
    for (int c = 0; c < 256; ++c) code[c] = 4;
    code['A'] = code['a'] = 0; code['C'] = code['c'] = 1; code['G'] = code['g'] = 2; code['T'] = code['t'] = 3;
    protein.assign(rows.size(), std::string());
    size_t missing = 0;
    for (size_t r = 0; r < rows.size(); ++r) {
        const auto& row = rows[r];
        auto& out = protein[r];
        out.resize(start.size());
        for (size_t c = 0; c < start.size(); ++c) {
            const uint8_t x = code[uint8_t(row[start[c]])], y = code[uint8_t(row[start[c] + 1])], z = code[uint8_t(row[start[c] + 2])];
            out[c] = table[x < 4 && y < 4 && z < 4 ? 16 * x + 4 * y + z : 64];
            missing += out[c] == '-';
        }
    }
    Translation t;
    t.taxa = rows.size(); t.codons = start.size(); t.missing_fraction = double(missing) / (double(rows.size()) * double(start.size()));
    return t;
}

// One record per name, the sequence on one line.
inline void write_rows(const std::string& path, const std::vector<std::string>& names, const std::vector<std::string>& rows) {
    std::string text;
    size_t size = 0;
    for (size_t i = 0; i < names.size(); ++i) size += names[i].size() + rows[i].size() + 3;
    text.reserve(size);
    for (size_t i = 0; i < names.size(); ++i) { text += '>'; text += names[i]; text += '\n'; text += rows[i]; text += '\n'; }
    json::write_file(path, text);
}

}}  // namespace rabbit_tree::marker
