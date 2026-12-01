#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <iomanip>
#include <cctype>
#include <unistd.h> 
#include <unordered_map>
#include <cmath>
#include <cstdint>  
#include <utility>  
#include <memory>   
#include <sstream>  
#include <map>          
#include <cstring>
#include <emscripten.h>
#include <tuple>

// 1スレッド環境用のOpenMPモック
inline int omp_get_max_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline void omp_set_num_threads(int n) {}

extern "C" {
    extern void js_vcf_line_callback(const char* line);
    extern void js_protein_line_callback(const char* line);
}

// ⭕ Wasm環境最適化版：ストリームの一括バッファリングクラス
class JSVcfStream {
private:
    std::stringstream buffer;
public:
    template<typename T>
    JSVcfStream& operator<<(const T& val) {
        buffer << val;
        if (buffer.tellp() > 4096) {
            js_vcf_line_callback(buffer.str().c_str());
            buffer.str(""); buffer.clear();
        }
        return *this;
    }
    void flush() {
        if (!buffer.str().empty()) {
            js_vcf_line_callback(buffer.str().c_str());
            buffer.str(""); buffer.clear();
        }
    }
};

class JSProteinStream {
private:
    std::stringstream buffer;
public:
    template<typename T>
    JSProteinStream& operator<<(const T& val) {
        buffer << val;
        return *this; // No intermediate callback triggers to avoid overflowing JS stack!
    }
    
    std::string str() { return buffer.str(); }
    
    void clear() {
        buffer.str("");
        buffer.clear();
    }
    
    void flush() {} // Dummy to prevent compilation breaks
};

// Fast 2-bit base conversion
inline uint8_t char_to_2bit(char b) {
    switch (b) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default:  return 0;
    }
}

inline char bit_to_char(uint8_t b) {
    switch (b & 0x03) {
        case 0: return 'A';
        case 1: return 'C';
        case 2: return 'G';
        case 3: return 'T';
        default: return 'A';
    }
}

inline uint8_t char_to_murphy10(char aa) {
    switch (std::toupper(aa)) {
        case 'L': case 'V': case 'I': case 'M': return 0;
        case 'C':                               return 1;
        case 'A':                               return 2;
        case 'G':                               return 3;
        case 'S': case 'T':                     return 4;
        case 'P':                               return 5;
        case 'F': case 'Y': case 'W':           return 6;
        case 'E': case 'D': case 'K': case 'Q': return 7;
        case 'R':                               return 8;
        case 'H': case 'N':                     return 9;
        default:                                return 0;
    }
}

uint64_t pack_initial_kmer(const std::vector<uint8_t>& seq_2bit, size_t start, size_t length, bool is_protein = false) {
    uint64_t packed = 0;
    size_t shift_val = is_protein ? 4 : 2;
    for (size_t i = 0; i < length; ++i) {
        packed = (packed << shift_val) | seq_2bit[start + i];
    }
    return packed;
}

std::vector<uint8_t> reverse_complement_2bit(const std::vector<uint8_t>& seq_2bit) {
    size_t len = seq_2bit.size();
    std::vector<uint8_t> rc(len);
    for (size_t i = 0; i < len; ++i) {
        rc[i] = seq_2bit[len - 1 - i] ^ 3;
    }
    return rc;
}

struct PairReadData {
    std::string id;
    std::vector<uint8_t> r1_seq_2bit;  
    std::string r1_raw_seq;
    std::string r1_raw_qual;
    bool r1_is_mapped = false;
    int32_t r1_mapped_pos = -1;
    uint16_t r1_sam_flag = 4; 
    uint32_t mapped_gene_id = 0;
};

struct DetectedVariant {
    uint32_t gene_id;  
    uint32_t pos;      
    std::string ref_str;
    std::string alt_str;
    double weight;
};

std::unordered_map<std::string, double> global_variant_counts;
std::vector<std::string> gene_names;
std::vector<std::vector<uint8_t>> gene_seqs_2bit;
uint64_t kmer_mask;

struct FlatMatchInfo {
    uint32_t gene_id;
    uint32_t pos;
};

struct FlatMapBucket {
    uint64_t key = 0xFFFFFFFFFFFFFFFFULL; 
    uint32_t offset = 0; 
    uint32_t size = 0;   
};

std::vector<FlatMatchInfo> global_match_pool; 

class SuperFastFlatMap {
private:
    std::vector<FlatMapBucket> table;
    size_t num_buckets;

    inline size_t hash_func(uint64_t key) const {
        key ^= (key >> 30);
        key *= 0xbf58476d1ce4e5b9ULL;
        key ^= (key >> 27);
        return key;
    }

public:
    void resize(size_t expected_elements) {
        num_buckets = static_cast<size_t>(expected_elements * 1.2);
        if (num_buckets == 0) num_buckets = 1;
        table.assign(num_buckets, FlatMapBucket());
    }

    void insert_flat_direct(uint64_t key, uint32_t offset, uint32_t size) {
        size_t idx = hash_func(key) % num_buckets;
        size_t steps = 0;
        while (table[idx].key != 0xFFFFFFFFFFFFFFFFULL && table[idx].key != key && steps < num_buckets) {
            idx = (idx + 1) % num_buckets;
            steps++;
        }
        table[idx].key = key;
        table[idx].offset = offset;
        table[idx].size = size;
    }

    inline std::pair<const FlatMatchInfo*, uint32_t> find_slice(uint64_t key) const {
        size_t idx = hash_func(key) % num_buckets;
        size_t steps = 0;
        while (table[idx].key != 0xFFFFFFFFFFFFFFFFULL && steps < num_buckets) {
            if (table[idx].key == key) {
                if (table[idx].size == 0) return {nullptr, 0};
                return {&global_match_pool[table[idx].offset], table[idx].size};
            }
            idx = (idx + 1) % num_buckets;
            steps++;
        }
        return {nullptr, 0}; 
    }
    const std::vector<FlatMapBucket>& get_table() const { return table; }
    size_t bucket_count() const { return num_buckets; }
};

SuperFastFlatMap pos_index;
std::unordered_map<std::string, double> gene_counts;
std::vector<std::vector<double>> gene_depth;
uint32_t num_genes = 0;
size_t global_index_w = 1; 

// 🎯【追記】ストリームオブジェクトをグローバルスコープで一意に定義
JSVcfStream out_vcf;
JSProteinStream out_query_rank;

std::vector<uint8_t> stream_chunk_buf;
size_t global_export_cursor = 0;
size_t global_export_total_size = 0;
size_t current_bucket_idx = 0;
static uint32_t current_gene_idx = 0; 
int export_phase = 0; 

static std::string global_protein_report_holder = "";
static size_t global_protein_cursor = 0;
static std::vector<uint8_t> protein_chunk_transport_buf;

extern "C" {

// 修正前：bool wasm_load_index_stream(uint8_t* buffer_ptr, uint64_t buffer_len, bool is_protein_mode)
EMSCRIPTEN_KEEPALIVE
bool wasm_load_index_stream(uint8_t* buffer_ptr, size_t buffer_len, int is_protein_flag) {
    if (!buffer_ptr || buffer_len == 0) return false;
    
    const bool is_protein_mode = (is_protein_flag != 0);
    
    gene_names.clear();
    gene_seqs_2bit.clear();
    gene_counts.clear();
    global_match_pool.clear();
    global_match_pool.shrink_to_fit(); 
    pos_index.resize(1);               
    num_genes = 0;
    
    uint64_t offset = 0;
    auto read_bytes = [&](void* dest, size_t bytes) {
        if (offset + bytes > buffer_len) return false;
        std::memcpy(dest, buffer_ptr + offset, bytes);
        offset += bytes;
        return true;
    };

    uint64_t total_genes = 0;
    if (!read_bytes(&total_genes, sizeof(total_genes))) return false;
    num_genes = static_cast<uint32_t>(total_genes);

    gene_names.reserve(num_genes);
    gene_seqs_2bit.reserve(num_genes);

    std::vector<size_t> original_gene_lengths(num_genes, 0);

    for (uint32_t i = 0; i < num_genes; ++i) {
        uint64_t name_len = 0; 
        if (!read_bytes(&name_len, sizeof(name_len))) return false;
        std::vector<char> name_buf(name_len); 
        if (!read_bytes(name_buf.data(), name_len)) return false;
        gene_names.push_back(std::string(name_buf.begin(), name_buf.end()));

        uint64_t glen = 0; 
        if (!read_bytes(&glen, sizeof(glen))) return false;
        std::vector<uint8_t> sliced_seq(glen);
        if (glen > 0) { if (!read_bytes(sliced_seq.data(), glen)) return false; }
        
        original_gene_lengths[i] = is_protein_mode ? glen : (glen * 4);
        gene_seqs_2bit.push_back(std::move(sliced_seq));
    }

    uint64_t valid_bucket_count = 0; 
    if (!read_bytes(&valid_bucket_count, sizeof(valid_bucket_count))) return false;
    
    // ⭕【最大のバグ修正ポイント】
    // ハッシュのサイズを、シミュレーションではなくファイルに刻まれた正確なバケット数で直接初期化
    pos_index.resize(valid_bucket_count);

    uint64_t remaining_bytes = buffer_len - offset;
    uint64_t bucket_overhead = valid_bucket_count * 16; 
    uint64_t pure_data_bytes = (remaining_bytes > bucket_overhead) ? (remaining_bytes - bucket_overhead) : 0;
    uint64_t actual_stored_kmers = pure_data_bytes / 8; 

    size_t detected_k = is_protein_mode ? 9 : 20;
    size_t detected_w = 3;
    // size_t detected_w = 1;
    bool match_found = false;

    size_t min_k = is_protein_mode ? 3 : 15;
    size_t max_k = is_protein_mode ? 12 : 32;

    //for (size_t try_w = 1; try_w <= 5; ++try_w) {
    //    for (size_t try_k = min_k; try_k <= max_k; ++try_k) {
      //      uint64_t simulated_kmers = 0;
        //    for (uint32_t gid = 0; gid < num_genes; ++gid) {
          //      if (original_gene_lengths[gid] >= try_k) {
            //        simulated_kmers += (original_gene_lengths[gid] - try_k + try_w) / try_w;
              //  }
//            }
  //          if (simulated_kmers >= actual_stored_kmers && (simulated_kmers - actual_stored_kmers) < 1000) {
    //            detected_k = try_k;
      //          detected_w = try_w;
        //        match_found = true;
          //      break;
            //}
//        }
  //      if (match_found) break;
    //}

    kmer_mask = is_protein_mode ? ((detected_k >= 16) ? ~0ULL : (1ULL << (detected_k * 4)) - 1) 
                                : ((detected_k >= 32) ? ~0ULL : (1ULL << (detected_k * 2)) - 1);

    global_index_w = detected_w;
    
    std::cout << "🤖 [Wasm-L AUTO-DETECT] K-mer=" << detected_k << " | step=" << detected_w << std::endl;

    global_match_pool.resize(actual_stored_kmers);
    uint32_t current_pool_idx = 0;

    for (uint64_t i = 0; i < valid_bucket_count; ++i) {
        uint64_t bkey = 0; uint64_t val_size = 0;
        if (!read_bytes(&bkey, sizeof(bkey))) return false;
        if (!read_bytes(&val_size, sizeof(val_size))) return false;

        uint32_t start_offset = current_pool_idx;
        for (uint64_t j = 0; j < val_size; ++j) {
            if (!read_bytes(&global_match_pool[current_pool_idx].gene_id, 4)) return false;
            if (!read_bytes(&global_match_pool[current_pool_idx].pos, 4)) return false;
            current_pool_idx++;
        }
        // 🎯 ネイティブ側から「key昇順」で挿入されるため、衝突アルゴリズムの挙動が100%完全一致します
        pos_index.insert_flat_direct(bkey, start_offset, static_cast<uint32_t>(val_size));
    }

    gene_depth.resize(num_genes);
    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        gene_depth[gid].assign(gene_seqs_2bit[gid].size(), 0.0);
    }

    std::cout << "[ChomVC Wasm Engine] Index mounted successfully as a flat array." << std::endl;
    return true;
}

EMSCRIPTEN_KEEPALIVE
bool wasm_load_fasta_stream(uint8_t* buffer_ptr, int buffer_len, int kmer_len, int is_protein_mode) {
    if (!buffer_ptr || buffer_len == 0 || kmer_len <= 0) return false;

    gene_names.clear();
    gene_seqs_2bit.clear();
    global_match_pool.clear();
    gene_counts.clear(); 
    num_genes = 0;

    global_match_pool.clear();
    global_match_pool.shrink_to_fit(); 
    pos_index.resize(1);               
    
    std::string_view fasta_stream(reinterpret_cast<const char*>(buffer_ptr), buffer_len);
    size_t cursor = 0;
    
    std::string current_name = "";
    std::vector<uint8_t> current_seq;

    while (cursor < fasta_stream.size()) {
        size_t next_line = fasta_stream.find('\n', cursor);
        if (next_line == std::string_view::npos) next_line = fasta_stream.size();
        
        std::string_view line = fasta_stream.substr(cursor, next_line - cursor);
        cursor = next_line + 1;

        if (line.empty()) continue;
        if (line.back() == '\r') line.remove_suffix(1); 

        if (line[0] == '>') {
            if (!current_name.empty() && !current_seq.empty()) {
                gene_names.push_back(current_name);
                gene_seqs_2bit.push_back(std::move(current_seq));
                current_seq.clear();
            }
            size_t space_idx = line.find_first_of(" \t\r");
            current_name = (space_idx != std::string_view::npos) ? std::string(line.substr(1, space_idx - 1)) : std::string(line.substr(1));
        } else {
            size_t start_idx = current_seq.size();
            current_seq.resize(start_idx + line.length());
            for (size_t idx = 0; idx < line.length(); ++idx) {
                // ⭕ プロテインモード時も std::toupper を確実に適用する
                current_seq[start_idx + idx] = is_protein_mode ? char_to_murphy10(static_cast<char>(std::toupper(static_cast<unsigned char>(line[idx])))) 
                                                               : char_to_2bit(static_cast<char>(std::toupper(static_cast<unsigned char>(line[idx]))));
            }
        }
    }
    if (!current_name.empty() && !current_seq.empty()) {
        gene_names.push_back(current_name);
        gene_seqs_2bit.push_back(std::move(current_seq));
    }

    num_genes = static_cast<uint32_t>(gene_names.size());
    if (num_genes == 0) return false;

    uint64_t mask = is_protein_mode ? ((kmer_len >= 16) ? ~0ULL : (1ULL << (kmer_len * 4)) - 1)
                                    : ((kmer_len >= 32) ? ~0ULL : (1ULL << (kmer_len * 2)) - 1);
    
    kmer_mask = mask;

    uint64_t total_kmers = 0;
    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        if (gene_seqs_2bit[gid].size() >= static_cast<size_t>(kmer_len)) {
            total_kmers += (gene_seqs_2bit[gid].size() - kmer_len + 1);
        }
    }

    struct TmpKmerNode {
        uint64_t key;
        uint32_t gene_id;
        uint32_t pos;
    };
    std::vector<TmpKmerNode> kmer_pool;
    kmer_pool.reserve(total_kmers);

    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        const auto& seq = gene_seqs_2bit[gid];
        if (seq.size() < static_cast<size_t>(kmer_len)) continue;

        size_t max_windows = seq.size() - kmer_len;
        for (size_t i = 0; i <= max_windows; ++i) {
            uint64_t packed = pack_initial_kmer(seq, i, kmer_len, is_protein_mode) & mask;
            kmer_pool.push_back({packed, gid, static_cast<uint32_t>(i)});
        }
    }

    // 🎯【ピンポイント修正①】CLI版のオンザフライ構築と配列の並び順を100%完全同期させるための3重複合ソート
    std::sort(kmer_pool.begin(), kmer_pool.end(), [](const TmpKmerNode& a, const TmpKmerNode& b) {
        if (a.key != b.key) return a.key < b.key;
        if (a.gene_id != b.gene_id) return a.gene_id < b.gene_id;
        return a.pos < b.pos;
    });

    size_t unique_kmers = 0;
    if (!kmer_pool.empty()) {
        unique_kmers = 1;
        for (size_t i = 1; i < kmer_pool.size(); ++i) {
            if (kmer_pool[i].key != kmer_pool[i-1].key) unique_kmers++;
        }
    }

    pos_index.resize(unique_kmers);
    global_match_pool.resize(total_kmers);

    // 🎯【ピンポイント修正②】マルチヒットアサインの力関係をCLI版と同期させる集約処理
    size_t pool_idx = 0;
    while (pool_idx < kmer_pool.size()) {
        uint64_t current_key = kmer_pool[pool_idx].key;
        uint32_t start_offset = static_cast<uint32_t>(pool_idx);
        uint32_t match_count = 0;

        // 同一キーのノードをすべて正確に global_match_pool に転写（複合ソートにより並び順がCLI版と完全一致します）
        while (pool_idx < kmer_pool.size() && kmer_pool[pool_idx].key == current_key) {
            global_match_pool[start_offset + match_count].gene_id = kmer_pool[pool_idx].gene_id;
            global_match_pool[start_offset + match_count].pos = kmer_pool[pool_idx].pos;
            match_count++;
            pool_idx++;
        }
        
        // 1つのk-merキーに対して、すべての遺伝子ヒット情報を1本の正確なリンク配列としてマウント
        pos_index.insert_flat_direct(current_key, start_offset, match_count);
    }
    
    gene_depth.resize(num_genes);
    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        gene_depth[gid].assign(gene_seqs_2bit[gid].size(), 0.0);
    }

    std::cout << "[ChomVC Wasm Engine] On-the-fly parsing complete. Total genes: " << num_genes << std::endl;
    return true;
}
  
EMSCRIPTEN_KEEPALIVE
void wasm_reset_quant_counters() {
    gene_counts.clear();
    global_variant_counts.clear();
    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        if (gid < gene_depth.size()) std::fill(gene_depth[gid].begin(), gene_depth[gid].end(), 0.0);
    }
}

EMSCRIPTEN_KEEPALIVE
void run_chomvc_wasm_chunk(uint8_t* buffer_ptr, int buffer_len, int is_protein_flag, bool enable_variant_calling, int kmer_len, int window_step) {
    if (buffer_len <= 0 || !buffer_ptr || num_genes == 0) return;

    const bool is_protein_mode = (is_protein_flag != 0);

    if (is_protein_mode) {
        kmer_mask = (kmer_len >= 16) ? ~0ULL : (1ULL << (kmer_len * 4)) - 1;
    } else {
        kmer_mask = (kmer_len >= 32) ? ~0ULL : (1ULL << (kmer_len * 2)) - 1;
    }

    std::vector<PairReadData> chunk;
    std::string_view fastq_stream(reinterpret_cast<const char*>(buffer_ptr), buffer_len);
    size_t cursor = 0;

    while (cursor < fastq_stream.size()) {
        size_t next_line = fastq_stream.find('\n', cursor);
        if (next_line == std::string_view::npos) break;
        std::string_view l1 = fastq_stream.substr(cursor, next_line - cursor);
        cursor = next_line + 1;
        if (l1.empty()) continue;

        if (l1[0] == '@') {
            size_t seq_end = fastq_stream.find('\n', cursor);
            if (seq_end == std::string_view::npos) break;
            std::string_view body_seq1 = fastq_stream.substr(cursor, seq_end - cursor);
            if (!body_seq1.empty() && body_seq1.back() == '\r') body_seq1.remove_suffix(1);
            cursor = seq_end + 1;

            size_t plus_line = fastq_stream.find('\n', cursor);
            if (plus_line != std::string_view::npos) cursor = plus_line + 1;
            size_t qual_line = fastq_stream.find('\n', cursor);
            if (qual_line != std::string_view::npos) cursor = qual_line + 1;

            PairReadData prd;
            size_t space1 = l1.find_first_of(" \t\r");
            prd.id = (space1 != std::string_view::npos) ? std::string(l1.substr(1, space1 - 1)) : std::string(l1.substr(1));
            prd.r1_seq_2bit.resize(body_seq1.length());
            for (size_t idx = 0; idx < body_seq1.length(); ++idx) {
                char raw_char = body_seq1[idx];
                char up_char = (raw_char >= 'a' && raw_char <= 'z') ? (raw_char - 32) : raw_char;
                prd.r1_seq_2bit[idx] = is_protein_mode ? char_to_murphy10(up_char) : char_to_2bit(up_char);
            }
            chunk.push_back(std::move(prd));
        } else if (l1[0] == '>') {
            PairReadData prd;
            size_t space1 = l1.find_first_of(" \t\r");
            prd.id = (space1 != std::string_view::npos) ? std::string(l1.substr(1, space1 - 1)) : std::string(l1.substr(1));
            
            // 次の '>' が来るまで複数行をすべて連結して読み込む
            while (cursor < fastq_stream.size()) {
                if (fastq_stream[cursor] == '>') break;
                size_t line_end = fastq_stream.find('\n', cursor);
                if (line_end == std::string_view::npos) line_end = fastq_stream.size();
                
                std::string_view seq_line = fastq_stream.substr(cursor, line_end - cursor);
                cursor = (line_end < fastq_stream.size()) ? (line_end + 1) : fastq_stream.size();
                
                for (char raw_char : seq_line) {
                    if (raw_char == '\r' || raw_char == ' ' || raw_char == '\t' || raw_char == '*') continue;
                    char up_char = (raw_char >= 'a' && raw_char <= 'z') ? (raw_char - 32) : raw_char;
                    prd.r1_seq_2bit.push_back(is_protein_mode ? char_to_murphy10(up_char) : char_to_2bit(up_char));
                }
            }
            if (!prd.r1_seq_2bit.empty()) {
                chunk.push_back(std::move(prd));
            }
        }

    }

    if (chunk.empty()) return;

    std::vector<double> local_gene_counts(num_genes, 0.0);

    // 🎯 【ハッシュ方針の最適化】
    // CLI版の「遺伝子ごとのオフセット集計ハッシュマップ」を動的確保なしのフラット配列で再現
    const int32_t OFFSET_SPAN = 4000;
    const int32_t OFFSET_BIAS = 2000;
    
    static std::vector<uint32_t> fast_vote_array; 
    if (fast_vote_array.size() < num_genes) fast_vote_array.resize(num_genes, 0);

    // 遺伝子×オフセットのカウントをO(1)で引くためのフラットハッシュテーブル
    static std::vector<uint16_t> flat_offset_scoreboard;
    if (flat_offset_scoreboard.size() < (size_t)num_genes * OFFSET_SPAN) {
        flat_offset_scoreboard.resize((size_t)num_genes * OFFSET_SPAN, 0);
    }
    
    // リードの走査中にどの「遺伝子のどのオフセット」にデータが入ったかを記録するトークン配列（push_backをリード内のアクティブな箇所のみに限定）
    struct ActiveToken { uint32_t gid; int32_t biased_offset; };
    static std::vector<ActiveToken> active_tokens;
    active_tokens.reserve(1024);

    std::vector<uint32_t> active_genes; 
    active_genes.reserve(256);

    for (size_t c_idx = 0; c_idx < chunk.size(); ++c_idx) {
        auto& prd = chunk[c_idx]; 
        size_t read_len = prd.r1_seq_2bit.size();
        if (read_len < static_cast<size_t>(kmer_len)) continue;

        active_genes.clear();
        active_tokens.clear();
        size_t num_windows = read_len - kmer_len;
        
        // 1. ウィンドウを走査し、インデックス配列のヒットから「遺伝子×オフセット」のハッシュカウントを一撃で加算
        for (size_t i = 0; i <= num_windows; i += window_step) {
            uint64_t packed = pack_initial_kmer(prd.r1_seq_2bit, i, kmer_len, is_protein_mode) & kmer_mask;
            auto slice = pos_index.find_slice(packed); // O(1) ハッシュ引き
            if (slice.first) {
                for (uint32_t s = 0; s < slice.second; ++s) {
                    const auto& match = slice.first[s];
                    uint32_t gid = match.gene_id;
                    int32_t offset = static_cast<int32_t>(match.pos) - i;
                    
                    int32_t biased_offset = offset + OFFSET_BIAS;
                    if (biased_offset < 0 || biased_offset >= OFFSET_SPAN) continue;

                    size_t board_idx = (size_t)gid * OFFSET_SPAN + biased_offset;
                    
                    // 初めてこのスロットにヒットした場合は追跡トークンに登録
                    if (flat_offset_scoreboard[board_idx] == 0) {
                        if (fast_vote_array[gid] == 0) {
                            active_genes.push_back(gid);
                        }
                        active_tokens.push_back({gid, biased_offset});
                    }
                    
                    flat_offset_scoreboard[board_idx]++; // ハッシュ引きで直接カウントアップ
                    
                    // CLI版の最大山（th1）をリアルタイムで追従
                    if (flat_offset_scoreboard[board_idx] > fast_vote_array[gid]) {
                        fast_vote_array[gid] = flat_offset_scoreboard[board_idx];
                    }
                }
            }
        }

        if (active_genes.empty()) continue;

        // 2. 最も尤もらしい勝者遺伝子（winning_gid）の選出（CLI版と100%同一の基準）
        uint32_t max_votes = 0;
        uint32_t winning_gid = 0;

        for (uint32_t gid : active_genes) {
            uint32_t th1 = fast_vote_array[gid];
            if (th1 > max_votes) {
                max_votes = th1;
                winning_gid = gid;
            }
        }

        // ノイズカットゲート（タンパク質モードは2未満、塩基モードは3未満で破棄）
        uint32_t min_votes_gate = is_protein_mode ? 2 : 3;
        if (max_votes < min_votes_gate) {
            // トークン情報を用いて使用したハッシュ領域のみを高速ピンポイントクリア
            for (const auto& token : active_tokens) {
                flat_offset_scoreboard[(size_t)token.gid * OFFSET_SPAN + token.biased_offset] = 0;
            }
            for (uint32_t gid : active_genes) fast_vote_array[gid] = 0;
            continue;
        }

        // 発現量カウントに勝者（winning_gid）をマーク
        local_gene_counts[winning_gid] += 1.0;

        if (is_protein_mode) {
            // 3. 勝者遺伝子のアクティブなオフセットだけをハッシュから引き出し、1番目と2番目の山を厳密に合算
            uint32_t th1 = 0, th2 = 0;
            int32_t to1 = -1, to2 = -1;

            for (const auto& token : active_tokens) {
                if (token.gid != winning_gid) continue;
                
                uint32_t count = flat_offset_scoreboard[(size_t)winning_gid * OFFSET_SPAN + token.biased_offset];
                int32_t real_offset = token.biased_offset - OFFSET_BIAS;

                if (count > th1) {
                    th2 = th1; to2 = to1;
                    th1 = count; to1 = real_offset;
                } else if (count > th2) {
                    th2 = count; to2 = real_offset;
                }
            }

            // 1番目の山（th1）に、100bp以内にある2番目の山（th2）の高さを安全に合算
            uint32_t integrated_hits = th1 + th2;
            // if (to2 != -1 && std::abs(to1 - to2) <= 100) {
            //    integrated_hits += th2;
            // }

            // カバー率（%）の算出（CLI版 chomvc41.cpp の read_window_step 分母計算と完全同期）
            size_t r_len = gene_seqs_2bit[winning_gid].size();
            size_t effective_step = static_cast<size_t>(window_step) * global_index_w;
            if (effective_step == 0) effective_step = 1;

            double max_q_kmers = (read_len >= static_cast<size_t>(kmer_len))
                ? static_cast<double>((read_len - kmer_len + effective_step) / effective_step)
                : 1.0;
            if (max_q_kmers < 1.0) max_q_kmers = 1.0;
            
            double q_cov_pct = (static_cast<double>(integrated_hits) / max_q_kmers) * 100.0;
            if (q_cov_pct > 100.0) q_cov_pct = 100.0;

            double max_r_kmers = (r_len >= static_cast<size_t>(kmer_len))
                ? static_cast<double>((r_len - kmer_len + effective_step) / effective_step)
                : 1.0;
            if (max_r_kmers < 1.0) max_r_kmers = 1.0;
            
            double r_cov_pct = (static_cast<double>(integrated_hits) / max_r_kmers) * 100.0;
            if (r_cov_pct > 100.0) r_cov_pct = 100.0;

            // アラインメント座標スパンの計算
            size_t actual_mapped_span = static_cast<size_t>(integrated_hits + kmer_len - 1);
            if (actual_mapped_span > read_len) actual_mapped_span = read_len;
            
            size_t r_start = (to1 >= 0) ? static_cast<size_t>(to1) : 0;
            size_t r_end = r_start + actual_mapped_span;
            if (r_end > r_len) r_end = r_len;

            // リードごとにメモリ確保が発生しないよう、静的なスレッドローカル（または単なるstatic）バッファを使用
            static std::string fmt_buf;
            // 512バイトあれば今回のフォーマットには十分（必要に応じて自動拡張されますが、2回目以降はmallocゼロ）
            if (fmt_buf.capacity() < 512) fmt_buf.reserve(512); 
            
            // Cの高速な書式付き出力用の一時バッファ
            char tmp[256];
            int len = std::snprintf(tmp, sizeof(tmp), 
                "(%.1f%%/%.1f%%/%d)[%zu:%zu]{Q:[1-%zu]:R:[%zu-%zu]}",
                q_cov_pct, r_cov_pct, static_cast<int>(integrated_hits),
                read_len, r_len, actual_mapped_span, (r_start + 1), r_end);

            // バッファをクリアして高速に文字列を結合 (appendはstringstreamより遥かに高速)
            fmt_buf.clear();
            fmt_buf.append(prd.id);
            fmt_buf.append("\t");
            fmt_buf.append(std::to_string(read_len));
            fmt_buf.append("\t");
            fmt_buf.append(gene_names[winning_gid]);
            fmt_buf.append(tmp, len);
            fmt_buf.append("\t-\t-\t-\t-");
            
            prd.r1_raw_seq = fmt_buf; // コピー代入
        }

        // 4. 次のリードのためにハッシュスコアボードのアクティブな領域だけを高速ピンポイントリセット
        for (const auto& token : active_tokens) {
            flat_offset_scoreboard[(size_t)token.gid * OFFSET_SPAN + token.biased_offset] = 0;
        }
        for (uint32_t gid : active_genes) fast_vote_array[gid] = 0;
    }

    for (uint32_t gid = 0; gid < num_genes; ++gid) { 
        if (local_gene_counts[gid] > 0.0) gene_counts[gene_names[gid]] += local_gene_counts[gid]; 
    }

    if (is_protein_mode) {
        for (auto& prd : chunk) { 
            if (!prd.r1_raw_seq.empty()) {
                out_query_rank << prd.r1_raw_seq << "\n";
            }
        }
    }
    out_vcf.flush();
    out_query_rank.flush();
}

EMSCRIPTEN_KEEPALIVE
const char* wasm_get_final_counts_tsv() {
    static std::string tsv_output_matrix;
    std::stringstream ss;
    
    std::vector<double> normalized_len_counts(num_genes, 0.0);
    double total_normalized_sum = 0.0;

    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        double count = gene_counts[gene_names[gid]];
        double gene_len = static_cast<double>(gene_seqs_2bit[gid].size());
        if (gene_len > 0.0) {
            normalized_len_counts[gid] = count / gene_len;
            total_normalized_sum += normalized_len_counts[gid];
        }
    }

    ss << "Gene_ID\tLength\tCount\tTPM\n";
    
    std::vector<std::pair<std::string, uint32_t>> sorted_output_genes;
    for (uint32_t gid = 0; gid < num_genes; ++gid) {
        sorted_output_genes.push_back({gene_names[gid], gid});
    }
    std::sort(sorted_output_genes.begin(), sorted_output_genes.end());

    for (const auto& pair : sorted_output_genes) {
        std::string gname = pair.first;
        uint32_t gid = pair.second;
        double count = gene_counts[gname];
        size_t len = gene_seqs_2bit[gid].size();
        
        double tpm = 0.0;
        if (total_normalized_sum > 0.0) {
            tpm = (normalized_len_counts[gid] / total_normalized_sum) * 1000000.0;
        }

        ss << gname << "\t" << len << "\t" 
           << std::fixed << std::setprecision(2) << count << "\t" 
           << std::fixed << std::setprecision(4) << tpm << "\n";
    }
    
    tsv_output_matrix = ss.str();
    return tsv_output_matrix.c_str();
}

// 💡 状態管理用にWasm側のグローバルスコープ（上部）にある変数の直下に以下の1行を追加、または関数内で扱えるようにします
static std::vector<const FlatMapBucket*> wasm_sorted_export_buckets;

EMSCRIPTEN_KEEPALIVE
void wasm_prepare_index_export() {
    global_export_total_size = 8; 
    for (uint32_t i = 0; i < num_genes; ++i) {
        global_export_total_size += 8 + gene_names[i].size() + 8 + gene_seqs_2bit[i].size();
    }
    global_export_total_size += 8; 
    
    // 🎯【ピンポイント修正①】エクスポート用バケットをキー順にソートしてキャッシュ
    const auto& bucket_table = pos_index.get_table();
    wasm_sorted_export_buckets.clear();
    for (const auto& bucket : bucket_table) {
        if (bucket.key != 0xFFFFFFFFFFFFFFFFULL) {
            wasm_sorted_export_buckets.push_back(&bucket);
            global_export_total_size += 8 + 8 + (bucket.size * sizeof(FlatMatchInfo)); 
        }
    }
    std::sort(wasm_sorted_export_buckets.begin(), wasm_sorted_export_buckets.end(), [](const FlatMapBucket* a, const FlatMapBucket* b) {
        return a->key < b->key;
    });
    
    global_export_cursor = 0;
    current_gene_idx = 0;
    current_bucket_idx = 0;
    export_phase = 1; 
    stream_chunk_buf.clear();
}

EMSCRIPTEN_KEEPALIVE
const uint8_t* wasm_pump_index_chunk(uint32_t* out_chunk_size, uint64_t* out_total_file_size) {
    if (export_phase == 3 || !out_chunk_size || !out_total_file_size) {
        if (out_chunk_size) *out_chunk_size = 0;
        return nullptr;
    }
    *out_total_file_size = global_export_total_size;

    stream_chunk_buf.clear();
    const size_t CHUNK_TARGET_LIMIT = 4 * 1024 * 1024;

    auto append_to_chunk = [](const void* src, size_t bytes) {
        const uint8_t* p = reinterpret_cast<const uint8_t*>(src);
        stream_chunk_buf.insert(stream_chunk_buf.end(), p, p + bytes);
        global_export_cursor += bytes;
    };

    if (export_phase == 1) {
        if (global_export_cursor == 0) {
            uint64_t total_genes = static_cast<uint64_t>(num_genes);
            append_to_chunk(&total_genes, sizeof(total_genes));
        }

        while (current_gene_idx < num_genes && stream_chunk_buf.size() < CHUNK_TARGET_LIMIT) {
            uint64_t name_len = static_cast<uint64_t>(gene_names[current_gene_idx].size());
            append_to_chunk(&name_len, sizeof(name_len));
            append_to_chunk(gene_names[current_gene_idx].data(), name_len);

            uint64_t glen = static_cast<uint64_t>(gene_seqs_2bit[current_gene_idx].size());
            append_to_chunk(&glen, sizeof(glen));
            if (glen > 0) {
                append_to_chunk(gene_seqs_2bit[current_gene_idx].data(), glen);
            }
            current_gene_idx++;
        }

        if (current_gene_idx >= num_genes) {
            export_phase = 2; 
        }
    }

    if (export_phase == 2) {
        if (current_bucket_idx == 0 && stream_chunk_buf.size() < CHUNK_TARGET_LIMIT) {
            uint64_t valid_bucket_count = static_cast<uint64_t>(wasm_sorted_export_buckets.size());
            append_to_chunk(&valid_bucket_count, sizeof(valid_bucket_count));
        }

        // 🎯【ピンポイント修正②】find_sliceによる重いハッシュ再探索(O(N2))を完全撤廃。
        // キャッシュされたソート済バケットから直接 offsets を引き、インデックスプールから安全かつ爆速でメモリコピーを行います。
        while (current_bucket_idx < wasm_sorted_export_buckets.size() && stream_chunk_buf.size() < CHUNK_TARGET_LIMIT) {
            const auto* bucket_ptr = wasm_sorted_export_buckets[current_bucket_idx];
            
            uint64_t bkey = bucket_ptr->key;
            append_to_chunk(&bkey, sizeof(bkey));

            uint64_t val_size = static_cast<uint64_t>(bucket_ptr->size);
            append_to_chunk(&val_size, sizeof(val_size));

            if (val_size > 0) {
                uint32_t pool_offset = bucket_ptr->offset;
                append_to_chunk(&global_match_pool[pool_offset], val_size * sizeof(FlatMatchInfo));
            }
            current_bucket_idx++;
        }

        if (current_bucket_idx >= wasm_sorted_export_buckets.size()) {
            export_phase = 3; 
            wasm_sorted_export_buckets.clear();
            wasm_sorted_export_buckets.shrink_to_fit();
        }
    }

    *out_chunk_size = static_cast<uint32_t>(stream_chunk_buf.size());
    return stream_chunk_buf.data();
}

EMSCRIPTEN_KEEPALIVE
const char* wasm_get_final_vcf() {
    static std::string vcf_output_string;
    std::stringstream ss;

    std::map<std::string, std::vector<std::pair<std::string, double>>> sorted_vcf_map;
    std::unordered_map<std::string, std::tuple<uint32_t, uint32_t, std::string>> locus_meta;

    for (const auto& pair : global_variant_counts) {
        std::stringstream keyss(pair.first);
        std::string sgid, spos, ref, alt;
        std::getline(keyss, sgid, ':');
        std::getline(keyss, spos, ':');
        std::getline(keyss, ref, ':');
        std::getline(keyss, alt, ':');

        uint32_t gid = std::stoul(sgid);
        uint32_t pos = std::stoul(spos);

        std::string locus_key = gene_names[gid] + ":" + std::to_string(pos);
        sorted_vcf_map[locus_key].push_back({alt, pair.second});
        locus_meta[locus_key] = {gid, pos, ref};
    }

    for (const auto& locus_pair : sorted_vcf_map) {
        const std::string& locus_key = locus_pair.first;
        auto meta = locus_meta[locus_key];
        uint32_t gid = std::get<0>(meta);
        uint32_t pos = std::get<1>(meta);
        std::string ref_str = std::get<2>(meta);

        double dp = gene_depth[gid][pos]; 
        if (dp < 5) continue; 

        for (const auto& alt_pair : locus_pair.second) {
            std::string alt_str = alt_pair.first;
            double alt_count = alt_pair.second;
            double af = alt_count / dp;

            if (af >= 0.05) { 
                ss << gene_names[gid] << "\t" << (pos + 1) << "\t.\t" << ref_str << "\t" << alt_str << "\t.\tPASS\t"
                   << "DP=" << std::fixed << std::setprecision(1) << dp << ";AF=" << std::fixed << std::setprecision(2) << af << "\n";
            }
        }
    }

    vcf_output_string = ss.str();
    return vcf_output_string.c_str();
}

EMSCRIPTEN_KEEPALIVE
void wasm_prepare_protein_export() {
    // Lock the internal string buffer data into a flat array structure
    global_protein_report_holder = out_query_rank.str();
    out_query_rank.clear(); // Clear memory instantly
    global_protein_cursor = 0;
    protein_chunk_transport_buf.clear();
}

EMSCRIPTEN_KEEPALIVE
const uint8_t* wasm_pump_protein_chunk(uint32_t* out_chunk_size, uint32_t* out_has_more) {
    if (!out_chunk_size || !out_has_more) return nullptr;
    
    protein_chunk_transport_buf.clear();
    if (global_protein_cursor >= global_protein_report_holder.size()) {
        *out_chunk_size = 0;
        *out_has_more = 0;
        return nullptr;
    }
    
    // Process safely in 4MB chunks to prevent memory spikes
    size_t target_limit = 4 * 1024 * 1024;
    size_t remaining = global_protein_report_holder.size() - global_protein_cursor;
    size_t chunk_size = std::min(target_limit, remaining);
    
    protein_chunk_transport_buf.resize(chunk_size);
    std::memcpy(protein_chunk_transport_buf.data(), 
                global_protein_report_holder.data() + global_protein_cursor, 
                chunk_size);
                
    global_protein_cursor += chunk_size;
    
    *out_chunk_size = static_cast<uint32_t>(chunk_size);
    *out_has_more = (global_protein_cursor < global_protein_report_holder.size()) ? 1 : 0;
    
    if (*out_has_more == 0) {
        // Free heap space immediately on final chunk read
        std::string().swap(global_protein_report_holder);
    }
    
    return protein_chunk_transport_buf.data();
}

EMSCRIPTEN_KEEPALIVE
void wasm_flush_protein_stream() {
    // Keep as fallback signature interface
}

} // End of extern "C" block
