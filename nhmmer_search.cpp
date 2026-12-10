// Serial long-target DNA search, following nhmmer 3.4 (vendor/hmmer34/LICENSE.txt).
// Only the fixed RabbitTree profile/FASTA search contract is exposed.
#include "nhmmer_search.h"
#include <stdexcept>

#ifdef RABBIT_TREE_HMMER34
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
extern "C" {
#include "hmmer.h"
#include "esl_sqio.h"
#include "esl_exponential.h"
#include "esl_gumbel.h"
}
static_assert(std::string_view(HMMER_VERSION) == "3.4" && std::string_view(EASEL_VERSION) == "0.49",
              "RabbitTree's nucleotide search requires HMMER 3.4 and Easel 0.49");
#endif

namespace rabbit_tree {
#ifdef RABBIT_TREE_HMMER34
namespace {
template<auto Destroy, class T>
auto own(T* pointer) {
    if (!pointer) throw std::runtime_error("Cannot allocate nhmmer search workspace");
    return std::unique_ptr<T, decltype(Destroy)>(pointer, Destroy);
}
void check(int status, std::string_view operation) {
    if (status != eslOK) throw std::runtime_error(std::string(operation) + " (Easel status " + std::to_string(status) + ")");
}
// The scanning form of HMMER 3.4's long-target pipeline. The window lists,
// background scratch and posterior workspace belong to one profile batch.
// In particular a scan of an unsuccessful strand allocates no new profile.
class WindowList {
public:
    P7_HMM_WINDOWLIST list{};
    WindowList() { check(p7_hmmwindow_init(&list), "Allocate window list"); }
    ~WindowList() { std::free(list.windows); }
    WindowList(const WindowList&) = delete;
    WindowList& operator=(const WindowList&) = delete;
};

class TargetSearch {
    P7_PIPELINE* p;
    P7_OPROFILE* om;
    P7_SCOREDATA* data;
    P7_BG* bg;
    P7_TOPHITS* hits;
    WindowList seeds, windows;
    std::unique_ptr<P7_BG, decltype(&p7_bg_Destroy)> scratch_bg;
    std::unique_ptr<ESL_SQ, decltype(&esl_sq_Destroy)> region;
    std::vector<float> emission_scores, emissions;

    void accept(P7_DOMAIN& domain, const ESL_SQ& source, int start, bool reversed, ESL_DSQ* bases) {
        // The score is adjusted from the envelope length to the model's MAXL
        // before the database-size adjustment. Preserve nhmmer's float stores.
        const int aligned = domain.jali - domain.iali + 1;
        if (aligned < 8) {
            p7_alidisplay_Destroy(domain.ad);
            domain.ad = nullptr;
            return;
        }
        const int envelope = domain.jenv - domain.ienv + 1;
        const int length = std::max(om->max_length, envelope);
        float bits = domain.envsc;
        bits -= 2 * std::log(2.0 / (envelope + 2));
        bits += 2 * std::log(2.0 / (om->max_length + 2));
        bits -= (envelope - aligned) * std::log(double(float(envelope) / (envelope + 2)));
        bits += (length - aligned) * std::log(double(float(om->max_length) / (om->max_length + 2)));
        float null_score;
        p7_bg_SetLength(bg, length);
        p7_bg_NullOne(bg, bases, length, &null_score);
        const float score = (bits - null_score) / eslCONST_LOG2;
        const double log_p = esl_exp_logsurv(score, om->evparam[p7_FTAU], om->evparam[p7_FLAMBDA]);
        P7_HIT* hit = nullptr;
        check(p7_tophits_CreateNextHit(hits, &hit), "Allocate hit");
        hit->dcl = static_cast<P7_DOMAIN*>(std::malloc(sizeof(P7_DOMAIN)));
        if (!hit->dcl) throw std::bad_alloc();
        *hit->dcl = domain;
        domain.ad = nullptr; // ownership passed to the result, including on exception
        domain.scores_per_pos = nullptr;
        hit->ndom = 1;
        hit->best_domain = 0;
        hit->window_length = om->max_length;
        hit->seqidx = p->nseqs;
        hit->subseq_start = source.start;
        auto& result = *hit->dcl;
        result.ad->L = -1; // full contig length is known at end of streaming input
        auto coordinate = [&](int64_t x) {
            return reversed ? source.start - (start + x) + 2 : source.start + start + x - 2;
        };
        result.ienv = coordinate(result.ienv);
        result.jenv = coordinate(result.jenv);
        result.iali = coordinate(result.iali);
        result.jali = coordinate(result.jali);
        result.ad->sqfrom = coordinate(result.ad->sqfrom);
        result.ad->sqto = coordinate(result.ad->sqto);
        hit->pre_score = bits / eslCONST_LOG2;
        hit->pre_lnP = esl_exp_logsurv(hit->pre_score, om->evparam[p7_FTAU], om->evparam[p7_FLAMBDA]);
        result.dombias = domain.domcorrection;
        hit->sum_score = hit->score = result.bitscore = score;
        hit->sum_lnP = hit->lnP = result.lnP = log_p;
        check(esl_strdup(source.name, -1, &hit->name), "Copy hit name");
        if (*source.acc) check(esl_strdup(source.acc, -1, &hit->acc), "Copy hit accession");
        if (*source.desc) check(esl_strdup(source.desc, -1, &hit->desc), "Copy hit description");
    }

    void posterior(const ESL_SQ& source, int start, int length, bool reversed) {
        ESL_DSQ* bases = source.dsq + start - 1;
        float null_score, bias, forward;
        p7_bg_SetLength(bg, length);
        p7_bg_NullOne(bg, bases, length, &null_score);
        p7_bg_FilterScore(bg, bases, length, &bias);
        bias -= null_score;
        p7_oprofile_ReconfigRestLength(om, length);
        check(p7_ForwardParser(bases, length, om, p->oxf, &forward), "Forward filter");
        const float corrected = null_score + bias * (double(float(std::min(length, p->B3)) / length));
        const float score = (forward - corrected) / eslCONST_LOG2;
        if (esl_exp_surv(score, om->evparam[p7_FTAU], om->evparam[p7_FLAMBDA]) > p->F3) return;

        check(esl_sq_SetName(region.get(), source.name), "Set region name");
        check(esl_sq_SetSource(region.get(), source.source), "Set region source");
        check(esl_sq_SetAccession(region.get(), source.acc), "Set region accession");
        check(esl_sq_SetDesc(region.get(), source.desc), "Set region description");
        region->n = length;
        region->L = -1;
        check(p7_omx_GrowTo(p->oxb, om->M, 0, length), "Grow backward matrix");
        check(p7_BackwardParser(bases, length, om, p->oxf, p->oxb, nullptr), "Backward pass");
        auto* owned_bases = region->dsq;
        region->dsq = bases;
        const int status = p7_domaindef_ByPosteriorHeuristics(region.get(), nullptr, om, p->oxf, p->oxb,
            p->fwd, p->bck, p->ddef, bg, true, scratch_bg.get(), emission_scores.data(), emissions.data());
        region->dsq = owned_bases;
        // Domain decoding in a window can exceed its numerical range.
        // nhmmer continues with the next Viterbi window in that case.
        if (status == eslERANGE) return;
        check(status, "Posterior domain alignment");
        for (int i = 0; i < p->ddef->ndom; ++i) accept(p->ddef->dcl[i], source, start, reversed, bases);
        p->ddef->ndom = 0;
    }

    void search_window(const ESL_SQ& source, const P7_HMM_WINDOW& seed, bool reversed) {
        const int length = seed.length;
        ESL_DSQ* bases = source.dsq + seed.n - 1;
        float null_score, msv, bias;
        p7_bg_SetLength(bg, length);
        p7_bg_NullOne(bg, bases, length, &null_score);
        p7_oprofile_ReconfigMSVLength(om, length);
        // A saturated byte MSV score is +inf and passes on to Viterbi.
        const int status = p7_MSVFilter(bases, length, om, p->oxf, &msv);
        if (status != eslERANGE) check(status, "MSV filter");
        if (esl_gumbel_surv((msv - null_score) / eslCONST_LOG2, om->evparam[p7_MMU], om->evparam[p7_MLAMBDA]) > p->F1) return;
        p7_bg_FilterScore(bg, bases, length, &bias);
        bias -= null_score;
        float corrected = null_score + bias * (float(std::min(length, p->B1)) / length);
        const float score = (msv - corrected) / eslCONST_LOG2;
        if (esl_gumbel_surv(score, om->evparam[p7_MMU], om->evparam[p7_MLAMBDA]) > p->F1) return;

        const int local_length = std::min(length, om->max_length);
        p7_bg_SetLength(bg, local_length);
        p7_bg_NullOne(bg, bases, local_length, &null_score);
        corrected = null_score + bias * double(float(std::min(length, p->B2)) / length);
        p7_oprofile_ReconfigRestLength(om, local_length);
        check(p7_omx_GrowTo(p->oxf, om->M, 0, length), "Grow Viterbi workspace");
        auto& list = windows.list;
        check(p7_ViterbiFilter_longtarget(bases, length, om, p->oxf, corrected, p->F2, &list), "Viterbi windows");
        check(p7_pli_ExtendAndMergeWindows(om, data, &list, 0.5f), "Merge Viterbi windows");
        const int limit = 80000;
        const int stride = limit - std::min(40000, om->max_length);
        // Split in the same order as nhmmer: appended windows are visited
        // after the original ones. The window array may move on insertion.
        for (int i = 0; i < list.count; ++i) {
            int remaining = list.windows[i].length;
            auto pos = list.windows[i].n;
            while (remaining > limit) {
                list.windows[i].length = limit;
                remaining -= stride;
                pos += stride;
                if (!p7_hmmwindow_new(&list, 0, pos, 0, 0, std::min(remaining, limit), 0, p7_NOCOMPLEMENT, remaining))
                    throw std::bad_alloc();
            }
        }
        for (int i = 0; i < list.count; ++i) {
            const auto& window = list.windows[i];
            posterior(source, seed.n + window.n - 1, window.length, reversed);
        }
    }

public:
    TargetSearch(P7_PIPELINE* pipeline, P7_OPROFILE* model, P7_SCOREDATA* scores, P7_BG* background, P7_TOPHITS* result)
        : p(pipeline), om(model), data(scores), bg(background), hits(result), scratch_bg(own<p7_bg_Destroy>(p7_bg_Clone(bg))),
          region(own<esl_sq_Destroy>(esl_sq_CreateDigital(om->abc))), emission_scores(4 * om->abc->Kp),
          emissions(size_t(om->abc->Kp) * (om->M + 1)) {}

    void scan(const ESL_SQ& source, bool reversed) {
        if (!source.n) return;
        check(p7_omx_GrowTo(p->oxf, om->M, 0, om->max_length), "Grow seed workspace");
        p7_oprofile_ReconfigMSVLength(om, om->max_length);
        auto& list = seeds.list;
        list.count = 0;
        check(p7_SSVFilter_longtarget(source.dsq, source.n, om, p->oxf, data, bg, p->F1, &list), "Seed windows");
        if (list.count == 0) return;
        check(p7_oprofile_GetFwdEmissionArray(om, bg, emissions.data()), "Prepare emission scores");
        if (!data->prefix_lengths) check(p7_hmm_ScoreDataComputeRest(om, data), "Prepare window extension");
        check(p7_pli_ExtendAndMergeWindows(om, data, &list, 0.0f), "Merge seed windows");
        for (int i = 0; i < list.count; ++i) search_window(source, list.windows[i], reversed);
    }
};

}

bool has_nhmmer_kernel() { return true; }

void search_nhmmer_batch(const char* profile_path, const char* fasta,
                         const char* table, const char* alignment_report) {
    impl_Init();
    check(p7_FLogsumInit(), "Initialize log-sum table");

    char error[eslERRBUFSIZE] = {};
    P7_HMMFILE* file = nullptr;
    const int open_status = p7_hmmfile_Open(profile_path, nullptr, &file, error);
    check(open_status, std::string(profile_path) + ": " + error);
    const auto profiles = own<p7_hmmfile_Close>(file);
    const auto alphabet = own<esl_alphabet_Destroy>(esl_alphabet_Create(eslDNA));
    auto* abc = alphabet.get();
    P7_HMM* model = nullptr;
    check(p7_hmmfile_Read(file, &abc, &model), std::string("Read DNA profile ") + profile_path);
    const auto hmm = own<p7_hmm_Destroy>(model);
    if (hmm->max_length == -1) check(p7_Builder_MaxLength(model, p7_DEFAULT_WINDOW_BETA), "Compute profile window length");
    P7_HMM* extra = nullptr;
    const int next_profile = p7_hmmfile_Read(file, &abc, &extra);
    if (extra) p7_hmm_Destroy(extra);
    if (next_profile != eslEOF) throw std::runtime_error("Expected one DNA profile in " + std::string(profile_path));

    ESL_SQFILE* input = nullptr;
    check(esl_sqfile_OpenDigital(abc, fasta, eslSQFILE_FASTA, nullptr, &input), std::string("Open FASTA ") + fasta);
    const auto sequences = own<esl_sqfile_Close>(input);
    const auto bg = own<p7_bg_Destroy>(p7_bg_Create(abc));
    const auto gm = own<p7_profile_Destroy>(p7_profile_Create(hmm->M, abc));
    const auto om = own<p7_oprofile_Destroy>(p7_oprofile_Create(hmm->M, abc));
    check(p7_ProfileConfig(model, bg.get(), gm.get(), 100, p7_LOCAL), "Configure local profile");
    check(p7_oprofile_Convert(gm.get(), om.get()), "Convert striped profile");
    const auto data = own<p7_hmm_ScoreDataDestroy>(p7_hmm_ScoreDataCreate(om.get(), nullptr));
    const auto hits = own<p7_tophits_Destroy>(p7_tophits_Create());
    // Null options select seed 42. Override the nucleotide CLI defaults
    // that differ from the generic pipeline, plus RabbitTree's -E/--incE/-Z.
    const auto pipeline = own<p7_pipeline_Destroy>(p7_pipeline_Create(nullptr, hmm->M, 100, true, p7_SEARCH_SEQS));
    pipeline->E = pipeline->incE = 1e-7;
    pipeline->F2 = 3e-3;
    pipeline->F3 = 3e-5;
    pipeline->B1 = 110;
    pipeline->Z = 10.0;
    pipeline->Z_setby = p7_ZSETBY_OPTION;
    pipeline->strands = p7_STRAND_BOTH;
    pipeline->block_length = 256 * 1024;
    pipeline->show_alignments = alignment_report != nullptr;
    check(p7_pli_NewModel(pipeline.get(), om.get(), bg.get()), "Initialize long-target search");

    TargetSearch scanner(pipeline.get(), om.get(), data.get(), bg.get(), hits.get());
    const auto forward = own<esl_sq_Destroy>(esl_sq_CreateDigital(abc));
    const auto reverse = own<esl_sq_Destroy>(esl_sq_CreateDigital(abc));
    std::vector<int64_t> lengths;
    int context = 0;
    for (;;) {
        const int status = esl_sqio_ReadWindow(input, context, pipeline->block_length, forward.get());
        if (status == eslEOF) break;
        if (status == eslEOD && context != 0) {
            lengths.push_back(forward->L);
            ++pipeline->nseqs;
            check(esl_sq_Reuse(forward.get()), "Reset target sequence");
            context = 0;
            continue;
        }
        check(status, fasta);
        forward->idx = lengths.size();
        check(p7_pli_NewSeq(pipeline.get(), forward.get()), "Initialize target sequence");
        pipeline->nres -= forward->C;
        auto search_strand = [&](ESL_SQ* sequence, int strand) {
            scanner.scan(*sequence, strand == p7_COMPLEMENT);
            check(p7_pipeline_Reuse(pipeline.get()), "Reset long-target search");
        };
        search_strand(forward.get(), p7_NOCOMPLEMENT);
        check(esl_sq_Copy(forward.get(), reverse.get()), "Copy reverse strand");
        check(esl_sq_ReverseComplement(reverse.get()), "Reverse complement");
        search_strand(reverse.get(), p7_COMPLEMENT);
        pipeline->nres += reverse->W;
        context = om->max_length;
    }
    check(p7_tophits_ComputeNhmmerEvalues(hits.get(), 20000000, om->max_length), "Compute hit E-values");
    check(p7_tophits_SortBySeqidxAndAlipos(hits.get()), "Sort target coordinates");
    for (size_t i = 0; i < hits->N; ++i) {
        auto& hit = *hits->hit[i];
        hit.dcl[0].ad->L = lengths.at(hit.seqidx);
    }
    check(p7_tophits_RemoveDuplicates(hits.get(), pipeline->use_bit_cutoffs), "Remove duplicate hits");
    check(p7_tophits_SortBySortkey(hits.get()), "Sort hits by significance");
    check(p7_tophits_Threshold(hits.get(), pipeline.get()), "Apply reporting thresholds");

    auto output = [](const char* path) {
        FILE* stream = std::fopen(path, "w");
        if (!stream) throw std::runtime_error("Cannot write " + std::string(path));
        return std::unique_ptr<FILE, decltype(&std::fclose)>(stream, &std::fclose);
    };
    auto tbl = output(table);
    check(p7_tophits_TabularTargets(tbl.get(), hmm->name, hmm->acc, hits.get(), pipeline.get(), true), "Write hit table");
    if (std::fprintf(tbl.get(), "# Query file:      %s\n# Target file:     %s\n# [ok]\n", profile_path, fasta) < 0)
        throw std::runtime_error("Write hit table trailer");
    if (std::fclose(tbl.release())) throw std::runtime_error("Flush hit table");
    if (alignment_report) {
        auto report = output(alignment_report);
        check(p7_tophits_Domains(report.get(), hits.get(), pipeline.get(), 0), "Write alignment report");
        if (std::fputs("\n//\n[ok]\n", report.get()) == EOF) throw std::runtime_error("Write alignment trailer");
        if (std::fclose(report.release())) throw std::runtime_error("Flush alignment report");
    }
}
#else
bool has_nhmmer_kernel() { return false; }
void search_nhmmer_batch(const char*, const char*, const char*, const char*) {
    throw std::runtime_error("Build with HMMER_SRC pointing to a configured HMMER 3.4 source tree");
}
#endif
}
