// bam_parse_tx.cpp - compact plain-BAM scan for transcript-compatible counting.
// Semantics for flags / aligned blocks match bam_parse_c3b.cpp (C3c gene counting):
//   eligible = primary mapped (not 0x4,0x100,0x800,0x400,0x200); chrom mapped to model.
// Extras: CIGAR N gaps are emitted as intron intervals (1-based inclusive).
// Output arrays are little-endian int32:
//   flags, pm_flags, pm_chrom, b_uid, b_ch, b_s, b_e, i_uid, i_ch, i_s, i_e
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <chrono>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

struct Ref { std::string name; int32_t len; };

int main(int argc, char** argv) {
    std::string bam, chrom_file, arrays_out, meta_out;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--bam" && i + 1 < argc) bam = argv[++i];
        else if (a == "--chroms" && i + 1 < argc) chrom_file = argv[++i];
        else if (a == "--arrays" && i + 1 < argc) arrays_out = argv[++i];
        else if (a == "--meta" && i + 1 < argc) meta_out = argv[++i];
        else { fprintf(stderr, "unknown arg %s\n", a.c_str()); return 2; }
    }
    if (bam.empty() || chrom_file.empty() || arrays_out.empty() || meta_out.empty()) {
        fprintf(stderr, "usage: bam_parse_tx --bam PLAIN.bam --chroms chroms.txt --arrays arrays.bin --meta meta.txt\n");
        return 2;
    }
    std::unordered_map<std::string, int32_t> chrom_map;
    {
        std::ifstream cf(chrom_file);
        if (!cf) { fprintf(stderr, "cannot open %s\n", chrom_file.c_str()); return 2; }
        std::string line; int32_t idx = 0;
        while (std::getline(cf, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            chrom_map[line] = idx++;
        }
    }
    int fd = open(bam.c_str(), O_RDONLY);
    if (fd < 0) { perror("open bam"); return 2; }
    struct stat st;
    if (fstat(fd, &st) != 0) { perror("fstat"); close(fd); return 2; }
    size_t size = (size_t)st.st_size;
    const uint8_t* mm = (const uint8_t*)mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
    if (mm == MAP_FAILED) { perror("mmap"); close(fd); return 2; }

    auto t0 = std::chrono::steady_clock::now();
    auto rd32 = [&](size_t o) -> int32_t { int32_t v; memcpy(&v, mm + o, 4); return v; };
    auto rdu32 = [&](size_t o) -> uint32_t { uint32_t v; memcpy(&v, mm + o, 4); return v; };
    auto rd16 = [&](size_t o) -> uint16_t { uint16_t v; memcpy(&v, mm + o, 2); return v; };

    if (size < 12 || memcmp(mm, "BAM\x01", 4) != 0) {
        fprintf(stderr, "plain BAM magic mismatch\n"); munmap((void*)mm, size); close(fd); return 3;
    }
    size_t off = 4;
    int32_t l_text = rd32(off); off += 4;
    if (l_text < 0 || off + (size_t)l_text + 4 > size) { fprintf(stderr, "bad header length\n"); return 3; }
    std::string header_text((const char*)(mm + off), (size_t)l_text);
    off += (size_t)l_text;
    int32_t n_ref = rd32(off); off += 4;
    if (n_ref < 0) { fprintf(stderr, "bad n_ref\n"); return 3; }
    std::vector<Ref> refs;
    std::vector<int32_t> ref_to_model;
    refs.reserve(n_ref); ref_to_model.reserve(n_ref);
    for (int i = 0; i < n_ref; ++i) {
        if (off + 4 > size) { fprintf(stderr, "truncated ref\n"); return 3; }
        int32_t l_name = rd32(off); off += 4;
        if (l_name < 0 || off + (size_t)l_name + 4 > size) { fprintf(stderr, "bad ref name\n"); return 3; }
        std::string name((const char*)(mm + off), (size_t)l_name);
        while (!name.empty() && name.back() == '\0') name.pop_back();
        off += (size_t)l_name;
        int32_t l_ref = rd32(off); off += 4;
        refs.push_back({name, l_ref});
        auto it = chrom_map.find(name);
        ref_to_model.push_back(it == chrom_map.end() ? -1 : it->second);
    }

    std::vector<int32_t> flags, pm_flags, pm_chrom, b_uid, b_ch, b_s, b_e;
    std::vector<int32_t> i_uid, i_ch, i_s, i_e;
    flags.reserve(9000000); pm_flags.reserve(8300000); pm_chrom.reserve(8300000);
    b_uid.reserve(9500000); b_ch.reserve(9500000); b_s.reserve(9500000); b_e.reserve(9500000);
    i_uid.reserve(2500000); i_ch.reserve(2500000); i_s.reserve(2500000); i_e.reserve(2500000);
    uint64_t n_records = 0, unknown_chrom = 0;
    const size_t n_ref_sz = ref_to_model.size();
    while (off + 4 <= size) {
        int32_t block_size = rd32(off);
        size_t rec_off = off + 4;
        if (block_size < 32 || rec_off + (size_t)block_size > size) {
            fprintf(stderr, "bad BAM block_size %d at %zu\n", block_size, off);
            munmap((void*)mm, size); close(fd); return 3;
        }
        int32_t ref_id = rd32(rec_off);
        int32_t pos0 = rd32(rec_off + 4);
        uint8_t l_read_name = mm[rec_off + 8];
        uint16_t n_cigar_op = rd16(rec_off + 12);
        uint16_t flag = rd16(rec_off + 14);
        (void)l_read_name;
        flags.push_back((int32_t)flag);
        ++n_records;
        if (flag & (0x4 | 0x100 | 0x800 | 0x400 | 0x200)) {
            off = rec_off + (size_t)block_size;
            continue;
        }
        int32_t uid = (int32_t)pm_flags.size();
        pm_flags.push_back((int32_t)flag);
        int32_t cm = (ref_id >= 0 && (size_t)ref_id < n_ref_sz) ? ref_to_model[(size_t)ref_id] : -1;
        pm_chrom.push_back(cm);
        if (cm < 0) {
            ++unknown_chrom;
            off = rec_off + (size_t)block_size;
            continue;
        }
        int32_t p = pos0 + 1;
        size_t cbase = rec_off + 32 + (size_t)mm[rec_off + 8];
        if (cbase > rec_off + (size_t)block_size) { fprintf(stderr, "bad cigar offset\n"); return 3; }
        for (uint16_t k = 0; k < n_cigar_op; ++k) {
            uint32_t c = rdu32(cbase + 4 * (size_t)k);
            int32_t ln = (int32_t)(c >> 4);
            int op = (int)(c & 0xF);
            if (op == 0 || op == 7 || op == 8) {
                if (ln > 0) {
                    b_uid.push_back(uid); b_ch.push_back(cm);
                    b_s.push_back(p); b_e.push_back(p + ln - 1);
                }
                p += ln;
            } else if (op == 3) { // N: reference skip = intron gap
                if (ln > 0) {
                    i_uid.push_back(uid); i_ch.push_back(cm);
                    i_s.push_back(p); i_e.push_back(p + ln - 1);
                }
                p += ln;
            } else if (op == 2) { // D
                p += ln;
            }
        }
        off = rec_off + (size_t)block_size;
    }
    auto t1 = std::chrono::steady_clock::now();
    double parse_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    FILE* af = fopen(arrays_out.c_str(), "wb");
    if (!af) { perror("arrays"); return 2; }
    auto write_arr = [&](const std::vector<int32_t>& v) -> bool {
        return v.empty() || fwrite(v.data(), 4, v.size(), af) == v.size();
    };
    bool ok = write_arr(flags) && write_arr(pm_flags) && write_arr(pm_chrom) &&
              write_arr(b_uid) && write_arr(b_ch) && write_arr(b_s) && write_arr(b_e) &&
              write_arr(i_uid) && write_arr(i_ch) && write_arr(i_s) && write_arr(i_e);
    fclose(af);
    if (!ok) { fprintf(stderr, "short array write\n"); return 2; }

    FILE* mf = fopen(meta_out.c_str(), "wb");
    if (!mf) { perror("meta"); return 2; }
    fprintf(mf, "%llu %llu %llu %llu %d %llu %.3f\n",
            (unsigned long long)n_records, (unsigned long long)pm_flags.size(),
            (unsigned long long)b_uid.size(), (unsigned long long)i_uid.size(),
            n_ref, (unsigned long long)unknown_chrom, parse_ms);
    for (const auto& r : refs) fprintf(mf, "%s\t%d\n", r.name.c_str(), r.len);
    fwrite(header_text.data(), 1, header_text.size(), mf);
    fclose(mf);
    munmap((void*)mm, size); close(fd);
    printf("{\"n_records\": %llu, \"n_eligible\": %zu, \"n_blocks\": %zu, \"n_introns\": %zu, \"n_refs\": %d, \"unknown_chrom\": %llu, \"parse_ms\": %.3f}\n",
           (unsigned long long)n_records, pm_flags.size(), b_uid.size(), i_uid.size(), n_ref,
           (unsigned long long)unknown_chrom, parse_ms);
    return 0;
}
