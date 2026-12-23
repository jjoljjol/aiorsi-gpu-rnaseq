// bam_scan_boundaries.cpp - minimal serial part for GPU BAM parsing.
// Scans only BAM header and variable record boundaries (block_size), writes
// int64 record start offsets (rec_off = offset of first field after block_size)
// and header/meta text. All field extraction / flag QC / CIGAR work is on GPU.
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <fstream>
#include <chrono>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

int main(int argc, char** argv) {
    std::string bam, off_out, meta_out;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--bam" && i + 1 < argc) bam = argv[++i];
        else if (a == "--offsets" && i + 1 < argc) off_out = argv[++i];
        else if (a == "--meta" && i + 1 < argc) meta_out = argv[++i];
        else { fprintf(stderr, "unknown arg %s\n", a.c_str()); return 2; }
    }
    if (bam.empty() || off_out.empty() || meta_out.empty()) {
        fprintf(stderr, "usage: bam_scan_boundaries --bam PLAIN.bam --offsets offsets.bin --meta meta.txt\n");
        return 2;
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
    if (size < 12 || memcmp(mm, "BAM\x01", 4) != 0) { fprintf(stderr, "bad plain BAM magic\n"); return 3; }
    size_t off = 4;
    int32_t l_text = rd32(off); off += 4;
    if (l_text < 0 || off + (size_t)l_text + 4 > size) { fprintf(stderr, "bad header\n"); return 3; }
    std::string header_text((const char*)(mm + off), (size_t)l_text);
    off += (size_t)l_text;
    int32_t n_ref = rd32(off); off += 4;
    if (n_ref < 0) { fprintf(stderr, "bad n_ref\n"); return 3; }
    struct Ref { std::string name; int32_t len; };
    std::vector<Ref> refs; refs.reserve(n_ref);
    for (int i = 0; i < n_ref; ++i) {
        if (off + 4 > size) { fprintf(stderr, "truncated ref\n"); return 3; }
        int32_t l_name = rd32(off); off += 4;
        if (l_name < 0 || off + (size_t)l_name + 4 > size) { fprintf(stderr, "bad ref name\n"); return 3; }
        std::string name((const char*)(mm + off), (size_t)l_name);
        while (!name.empty() && name.back() == '\0') name.pop_back();
        off += (size_t)l_name;
        int32_t l_ref = rd32(off); off += 4;
        refs.push_back({name, l_ref});
    }
    std::vector<int64_t> offsets;
    offsets.reserve(9000000);
    while (off + 4 <= size) {
        int32_t block_size = rd32(off);
        size_t rec_off = off + 4;
        if (block_size < 32 || rec_off + (size_t)block_size > size) {
            fprintf(stderr, "bad block size %d at %zu\n", block_size, off);
            munmap((void*)mm, size); close(fd); return 3;
        }
        offsets.push_back((int64_t)rec_off);
        off = rec_off + (size_t)block_size;
    }
    auto t1 = std::chrono::steady_clock::now();
    double scan_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    FILE* of = fopen(off_out.c_str(), "wb");
    if (!of) { perror("offsets"); return 2; }
    if (!offsets.empty() && fwrite(offsets.data(), 8, offsets.size(), of) != offsets.size()) { fprintf(stderr, "short offsets write\n"); return 2; }
    fclose(of);
    FILE* mf = fopen(meta_out.c_str(), "wb");
    if (!mf) { perror("meta"); return 2; }
    fprintf(mf, "%llu %d %lld %.3f\n", (unsigned long long)offsets.size(), n_ref, (long long)size, scan_ms);
    for (const auto& r : refs) fprintf(mf, "%s\t%d\n", r.name.c_str(), r.len);
    fwrite(header_text.data(), 1, header_text.size(), mf);
    fclose(mf);
    munmap((void*)mm, size); close(fd);
    printf("{\"n_records\": %llu, \"n_ref\": %d, \"bam_size\": %lld, \"scan_ms\": %.3f}\n",
           (unsigned long long)offsets.size(), n_ref, (long long)size, scan_ms);
    return 0;
}
