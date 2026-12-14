// pipeline JSON: the exact text the page reads. Values are illustrative, not measured
// data; only the layout matters here. The page's own tests (Node) check that JavaScript's
// JSON.parse reads it.

#include "arise/pipeline/json.hpp"

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/error.hpp"
#include "arise/core/units.hpp"
#include "arise/filter/groups.hpp"
#include "arise/filter/proton_groups.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/peak_csv.hpp"
#include "arise/io/pubchem.hpp"
#include "arise/nmr1d/dept.hpp"
#include "arise/pipeline/pipeline.hpp"
#include "test_molecules.hpp"

#include <gtest/gtest.h>

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace {

using arise::core::Ppm;
using arise::nmr1d::CarbonType;
using arise::nmr1d::CarbonTypeSet;
using arise::pipeline::json_string;
using arise::pipeline::to_json;
using arise::pipeline::url_json;

TEST(PipelineJson, StringsEscapeQuotesBackslashesAndControlCharacters) {
    EXPECT_EQ(json_string("plain"), "\"plain\"");
    EXPECT_EQ(json_string(""), "\"\"");
    EXPECT_EQ(json_string("x\"y\\z"), "\"x\\\"y\\\\z\"");
    EXPECT_EQ(json_string("line\nnext\r\ttab"), "\"line\\nnext\\r\\ttab\"");
    EXPECT_EQ(json_string(std::string{"\x01\x1f", 2}), "\"\\u0001\\u001f\"");
    EXPECT_EQ(json_string(std::string{"nul\0x", 5}), "\"nul\\u0000x\"");
    // UTF-8 passes through unchanged ("delta 170" with a Greek delta).
    EXPECT_EQ(json_string("\xce\xb4 170"), "\"\xce\xb4 170\"");
    // A slash needs no escaping; a backslash (also a SMILES stereo bond) does.
    EXPECT_EQ(json_string("x/y\\z"), "\"x/y\\\\z\"");
}

TEST(PipelineJson, ErrorNamesItsCode) {
    const arise::core::Error error{
        .code = arise::core::ErrorCode::ParseError,
        .message = "line 2: \"x\"",
    };
    EXPECT_EQ(to_json(error), "{\"error\":{\"code\":\"" +
                                  std::string{arise::core::to_string(error.code)} +
                                  "\",\"message\":\"line 2: \\\"x\\\"\"}}");
}

TEST(PipelineJson, Url) {
    EXPECT_EQ(url_json("https://example.org/a?b=c"), "{\"url\":\"https://example.org/a?b=c\"}");
}

TEST(PipelineJson, GroupNamesInTheEngineOrder) {
    std::string expected = "[";
    for (const auto group : arise::chem::kAllGroups) {
        expected += (expected.size() > 1 ? "," : "") + json_string(arise::chem::to_string(group));
    }
    expected += ']';
    EXPECT_EQ(arise::pipeline::groups_json(), expected);
}

TEST(PipelineJson, PeaksListTheirPossibleTypesInOrder) {
    const std::vector<arise::nmr1d::CarbonAssignment> peaks{
        {.shift = Ppm{29.5}, .possible = CarbonTypeSet{CarbonType::CH2}},
        {
            .shift = Ppm{170.0},
            .possible = CarbonTypeSet{CarbonType::CH3} | CarbonTypeSet{CarbonType::C},
        },
        {.shift = Ppm{-1.25}, .possible = CarbonTypeSet::all()},
    };
    EXPECT_EQ(to_json(peaks),
              "[{\"shift\":29.5,\"types\":[\"CH2\"]},"
              "{\"shift\":170,\"types\":[\"C\",\"CH3\"]},"
              "{\"shift\":-1.25,\"types\":[\"C\",\"CH\",\"CH2\",\"CH3\"]}]");
    EXPECT_EQ(to_json(std::vector<arise::nmr1d::CarbonAssignment>{}), "[]");
}

TEST(PipelineJson, ShiftsUseAtMostSixDecimals) {
    const std::vector<arise::nmr1d::CarbonAssignment> peaks{
        {.shift = Ppm{0.1234567}, .possible = CarbonTypeSet{CarbonType::C}},
        {.shift = Ppm{0.0}, .possible = CarbonTypeSet{CarbonType::C}},
        {.shift = Ppm{-0.0000001}, .possible = CarbonTypeSet{CarbonType::C}},
    };
    // A value that rounds to zero is written "0", never "-0".
    EXPECT_EQ(to_json(peaks),
              "[{\"shift\":0.123457,\"types\":[\"C\"]},"
              "{\"shift\":0,\"types\":[\"C\"]},{\"shift\":0,\"types\":[\"C\"]}]");
}

// A 13C window used by the suggestion tests below.
arise::filter::HallmarkWindow ketone_window() {
    arise::filter::HallmarkWindow window;
    window.group = arise::chem::Group::Ketone;
    window.hallmark = "carbonyl carbon";
    window.types = CarbonTypeSet{CarbonType::C};
    window.low = Ppm{195.5};
    window.high = Ppm{215.25};
    window.n = 812;
    window.molecules = 790;
    window.source = arise::filter::WindowSource::Percentiles;
    return window;
}

TEST(PipelineJson, CarbonSuggestionsNameTheirSpectrum) {
    const auto window = ketone_window();
    auto lab = window;
    lab.hallmark = "our \"ketone\"";
    lab.source = arise::filter::WindowSource::Lab;
    lab.n = 0;
    lab.molecules = 0;
    auto few = window;
    few.source = arise::filter::WindowSource::MeasuredRange;
    const arise::pipeline::Suggestions suggestions{
        .carbon =
            {
                {
                    .group = arise::chem::Group::Ketone,
                    .evidence =
                        {
                            {.peak = 3, .shift = Ppm{208.5}, .window = window},
                            {.peak = 3, .shift = Ppm{208.5}, .window = lab},
                            {.peak = 4, .shift = Ppm{199}, .window = few},
                        },
                },
            },
        .proton = {},
    };
    const std::string ketone{arise::chem::to_string(arise::chem::Group::Ketone)};
    const std::string head =
        R"({"spectrum":"13C","peak":3,"shift":208.5,"hallmark":"carbonyl carbon","types":["C"],"low":195.5,"high":215.25,)";
    EXPECT_EQ(
        to_json(suggestions),
        R"([{"group":")" + ketone + R"(","evidence":[)" + head +
            R"("n":812,"molecules":790,"source":"percentiles"},)" +
            R"({"spectrum":"13C","peak":3,"shift":208.5,"hallmark":"our \"ketone\"","types":["C"],)" +
            R"("low":195.5,"high":215.25,"n":0,"molecules":0,"source":"lab"},)" +
            R"({"spectrum":"13C","peak":4,"shift":199,"hallmark":"carbonyl carbon","types":["C"],)" +
            R"("low":195.5,"high":215.25,"n":812,"molecules":790,)" +
            R"("source":"measured range"}]}])");
    EXPECT_EQ(to_json(arise::pipeline::Suggestions{}), "[]");
}

// A 1H window used by the suggestion tests below.
arise::filter::ProtonWindow methoxy_window() {
    return {
        .group = arise::chem::Group::Methoxy,
        .hallmark = "O-CH3 carbon",
        .type = CarbonType::CH3,
        .low = Ppm{3.04},
        .high = Ppm{4.31},
        .n = 1082,
        .molecules = 807,
        .precision = 0.719,
        .base_rate = 0.14,
        .round1 = true,
    };
}

TEST(PipelineJson, ProtonSuggestionsCarryCountsAndPrecision) {
    const arise::pipeline::Suggestions suggestions{
        .carbon = {},
        .proton =
            {
                {
                    .group = arise::chem::Group::Methoxy,
                    .evidence =
                        {
                            {
                                .peak = 0,
                                .shift = Ppm{3.81},
                                .protons = 3,
                                .window = methoxy_window(),
                            },
                            {
                                .peak = 2,
                                .shift = Ppm{3.9},
                                .protons = std::nullopt,
                                .window = methoxy_window(),
                            },
                        },
                },
            },
    };
    const std::string methoxy{arise::chem::to_string(arise::chem::Group::Methoxy)};
    const std::string tail =
        R"("hallmark":"O-CH3 carbon","h_count":"CH3","low":3.04,"high":4.31,"n":1082,"molecules":807,"precision":0.719,"base_rate":0.14})";
    EXPECT_EQ(to_json(suggestions),
              R"([{"group":")" + methoxy + R"(","evidence":[)" +
                  R"({"spectrum":"1H","peak":0,"shift":3.81,"protons":3,)" + tail + "," +
                  R"({"spectrum":"1H","peak":2,"shift":3.9,"protons":null,)" + tail + "]}]");
}

TEST(PipelineJson, SuggestionsMergePerGroupInEngineOrderCarbonFirst) {
    // Ketone (13C only) comes before methoxy (both spectra) in kAllGroups order; within a
    // group, 13C evidence comes before 1H evidence.
    auto methoxy_13c = ketone_window();
    methoxy_13c.group = arise::chem::Group::Methoxy;
    const arise::pipeline::Suggestions suggestions{
        .carbon =
            {
                {
                    .group = arise::chem::Group::Ketone,
                    .evidence = {{.peak = 1, .shift = Ppm{208.5}, .window = ketone_window()}},
                },
                {
                    .group = arise::chem::Group::Methoxy,
                    .evidence = {{.peak = 0, .shift = Ppm{55.9}, .window = methoxy_13c}},
                },
            },
        .proton =
            {
                {
                    .group = arise::chem::Group::Methoxy,
                    .evidence =
                        {{.peak = 0, .shift = Ppm{3.81}, .protons = 3, .window = methoxy_window()}},
                },
            },
    };
    const auto text = to_json(suggestions);
    const auto ketone = text.find(R"("group":"ketone")");
    const auto methoxy = text.find(R"("group":"methoxy")");
    const auto carbon = text.find(R"("spectrum":"13C","peak":0)");
    const auto proton = text.find(R"("spectrum":"1H")");
    ASSERT_NE(ketone, std::string::npos);
    ASSERT_NE(methoxy, std::string::npos);
    EXPECT_LT(ketone, methoxy);
    EXPECT_LT(methoxy, carbon);
    EXPECT_LT(carbon, proton);
    EXPECT_EQ(text.find(R"("group":"methoxy")", methoxy + 1), std::string::npos);  // once
}

TEST(PipelineJson, ProtonPeaksListShiftAndCount) {
    const std::vector<arise::io::ObservedPeak> peaks{
        {.shift = Ppm{3.81}, .integral = 3.0},
        {.shift = Ppm{7.26}, .integral = std::nullopt},
        {.shift = Ppm{1.2}, .integral = 2.6},
    };
    EXPECT_EQ(to_json(peaks), R"([{"shift":3.81,"protons":3},{"shift":7.26,"protons":null},)"
                              R"({"shift":1.2,"protons":3}])");
    EXPECT_EQ(arise::pipeline::protons_json(std::nullopt), "null");
}

TEST(PipelineJson, HsqcPeaksListBothShiftsAndTheIntensity) {
    const std::vector<arise::io::CorrelationPeak> peaks{
        {
            .proton = arise::core::Ppm{7.28},
            .carbon = arise::core::Ppm{128.4},
            .intensity = -0.8,
        },
        {
            .proton = arise::core::Ppm{2.65},
            .carbon = arise::core::Ppm{29},
            .intensity = std::nullopt,
        },
    };
    EXPECT_EQ(arise::pipeline::hsqc_json(peaks),
              R"([{"proton":7.28,"carbon":128.4,"intensity":-0.8},)"
              R"({"proton":2.65,"carbon":29,"intensity":null}])");
    EXPECT_EQ(arise::pipeline::hsqc_json(std::nullopt), "null");
}

TEST(PipelineJson, Ranking) {
    using arise::test::compound_cid;
    using arise::test::compound_smiles;
    const auto acetone = compound_smiles("Acetone");
    const auto oxide = compound_smiles("Propylene Oxide");
    const auto mixture_smiles = acetone + "." + oxide;
    arise::pipeline::Ranking ranking;
    ranking.formula = "C3H6O";
    ranking.rows = 5;
    ranking.removed = {
        {.cid = 7, .smiles = mixture_smiles, .reason = arise::io::RemovalReason::Mixture},
        {.cid = 9, .smiles = acetone, .reason = arise::io::RemovalReason::DuplicateConnectivity},
    };
    arise::pipeline::RankedCandidate first;
    first.cid = static_cast<std::uint64_t>(compound_cid("Acetone"));
    first.smiles = acetone;
    first.verdict = {.tier = arise::filter::Tier::Active, .reasons = {}};
    first.assumed_overlaps = 1;
    first.environments_fewest = 2;
    first.environments_most = 2;
    first.notes = {"assumes 1 overlapping peak"};
    arise::pipeline::RankedCandidate second;
    second.cid = static_cast<std::uint64_t>(compound_cid("Propylene Oxide"));
    second.smiles = oxide;
    second.verdict = {.tier = arise::filter::Tier::Eliminated, .reasons = {"no \"ketone\""}};
    ranking.candidates = {first, second};

    const std::string mixture{arise::io::to_string(arise::io::RemovalReason::Mixture)};
    const std::string duplicate{
        arise::io::to_string(arise::io::RemovalReason::DuplicateConnectivity)};
    const std::string active{arise::filter::to_string(arise::filter::Tier::Active)};
    const std::string eliminated{arise::filter::to_string(arise::filter::Tier::Eliminated)};
    // None of these SMILES contains a character JSON escapes.
    EXPECT_EQ(to_json(ranking),
              R"({"formula":"C3H6O","rows":5,"removed":[{"cid":7,"smiles":")" + mixture_smiles +
                  R"(","reason":")" + mixture + R"("},{"cid":9,"smiles":")" + acetone +
                  R"(","reason":")" + duplicate + R"("}],"candidates":[{"cid":)" +
                  std::to_string(first.cid) + R"(,"smiles":")" + acetone + R"(","tier":")" +
                  active + R"(","reasons":[],"notes":["assumes 1 overlapping peak"],)" +
                  R"("assumed_overlaps":1,"environments_fewest":2,"environments_most":2,)" +
                  R"("prediction":null,"hsqc":null,"hmbc":null,"combined":null},)" + R"({"cid":)" +
                  std::to_string(second.cid) + R"(,"smiles":")" + oxide + R"(","tier":")" +
                  eliminated + R"(","reasons":["no \"ketone\""],"notes":[],)" +
                  R"("assumed_overlaps":0,"environments_fewest":0,"environments_most":0,)" +
                  R"("prediction":null,"hsqc":null,"hmbc":null,"combined":null}]})");
}

// A candidate scored by predicted 13C shifts (ADR 0004) carries its score and, per carbon
// group, the atoms, the prediction, the widest radius matched, the peak and the cost.
TEST(PipelineJson, RankedCandidateWithAPrediction) {
    arise::pipeline::Ranking ranking;
    ranking.formula = "C3H6O";
    arise::pipeline::RankedCandidate scored;
    scored.cid = 180;
    scored.smiles = arise::test::compound_smiles("Acetone");
    scored.verdict = {.tier = arise::filter::Tier::Active, .reasons = {}};
    scored.prediction = arise::predict::CarbonScore{
        .score = 0.12345,
        .unexplained = 1,
        .overlaps = 0,
        .groups =
            {
                {
                    .atoms = {0, 3},
                    .predicted = arise::core::Ppm{30.85},
                    .radius = 4,
                    .peak = 1,
                    .cost = 0.0625,
                    .overlap = false,
                },
                {
                    .atoms = {1},
                    .predicted = std::nullopt,
                    .radius = -1,
                    .peak = 0,
                    .cost = 1,
                    .overlap = true,
                },
            },
    };
    ranking.candidates = {scored};
    const std::string active{arise::filter::to_string(arise::filter::Tier::Active)};
    EXPECT_EQ(to_json(ranking),
              R"({"formula":"C3H6O","rows":0,"removed":[],"candidates":[{"cid":180,)"
              R"("smiles":")" +
                  scored.smiles + R"(","tier":")" + active +
                  R"(","reasons":[],"notes":[],"assumed_overlaps":0,"environments_fewest":0,)"
                  R"("environments_most":0,"prediction":{"score":0.123,"unexplained":1,)"
                  R"("overlaps":0,"groups":[{"atoms":[0,3],"predicted":30.85,"radius":4,)"
                  R"("peak":1,"cost":0.063,"overlap":false},{"atoms":[1],"predicted":null,)"
                  R"("radius":-1,"peak":0,"cost":1,"overlap":true}]},"hsqc":null,)"
                  R"("hmbc":null,"combined":null}]})");
}

// A candidate scored against an HSQC (P4) also carries the HSQC score, the 13C offset
// subtracted under variant B2, each predicted cross peak (slot) with what it was paired with,
// and the combined score the ranking used. Illustrative numbers.
TEST(PipelineJson, RankedCandidateWithAnHsqc) {
    arise::pipeline::Ranking ranking;
    ranking.formula = "C3H6O";
    arise::pipeline::RankedCandidate scored;
    scored.cid = 180;
    scored.smiles = arise::test::compound_smiles("Acetone");
    scored.verdict = {.tier = arise::filter::Tier::Active, .reasons = {}};
    scored.prediction =
        arise::predict::CarbonScore{.score = 0.5, .unexplained = 0, .overlaps = 0, .groups = {}};
    scored.hsqc = arise::predict::HsqcScore{
        .score = 0.25,
        .unexplained = 1,
        .overlaps = 0,
        .carbon_offset = arise::core::Ppm{-1.5},
        .slots =
            {
                {
                    .atoms = {0, 3},
                    .carbon = arise::core::Ppm{30.85},
                    .proton = arise::core::Ppm{2.1},
                    .carbon_radius = 4,
                    .proton_radius = 3,
                    .second = false,
                    .peak = 1,
                    .cost = 0.33333,
                    .overlap = false,
                },
                {
                    .atoms = {5},
                    .carbon = std::nullopt,
                    .proton = std::nullopt,
                    .carbon_radius = -1,
                    .proton_radius = -1,
                    .second = true,
                    .peak = 0,
                    .cost = 1,
                    .overlap = true,
                },
            },
    };
    scored.combined = 1.0;
    ranking.candidates = {scored};
    const std::string active{arise::filter::to_string(arise::filter::Tier::Active)};
    EXPECT_EQ(
        to_json(ranking),
        R"({"formula":"C3H6O","rows":0,"removed":[],"candidates":[{"cid":180,)"
        R"("smiles":")" +
            scored.smiles + R"(","tier":")" + active +
            R"(","reasons":[],"notes":[],"assumed_overlaps":0,"environments_fewest":0,)"
            R"("environments_most":0,"prediction":{"score":0.5,"unexplained":0,)"
            R"("overlaps":0,"groups":[]},"hsqc":{"score":0.25,"unexplained":1,)"
            R"("overlaps":0,"carbon_offset":-1.5,"slots":[{"atoms":[0,3],)"
            R"("carbon":30.85,"proton":2.1,"carbon_radius":4,"proton_radius":3,)"
            R"("second":false,"peak":1,"cost":0.333,"overlap":false},{"atoms":[5],)"
            R"("carbon":null,"proton":null,"carbon_radius":-1,"proton_radius":-1,)"
            R"("second":true,"peak":0,"cost":1,"overlap":true}]},"hmbc":null,"combined":1}]})");
}

TEST(PipelineJson, HmbcPeaksAreListedAsHsqcPeaksAre) {
    const std::vector<arise::io::CorrelationPeak> peaks{
        {
            .proton = arise::core::Ppm{7.28},
            .carbon = arise::core::Ppm{128.4},
            .intensity = 0,
        },
    };
    EXPECT_EQ(arise::pipeline::hmbc_json(peaks),
              R"([{"proton":7.28,"carbon":128.4,"intensity":0}])");
    EXPECT_EQ(arise::pipeline::hmbc_json(std::nullopt), "null");
}

// The HMBC score lists its counts and, per cross peak in the list's order, the verdict and
// the bond count (null when unknown or without a path).
TEST(PipelineJson, RankedCandidateWithAnHmbc) {
    arise::pipeline::Ranking ranking;
    ranking.formula = "C3H6O";
    arise::pipeline::RankedCandidate scored;
    scored.cid = 180;
    scored.smiles = arise::test::compound_smiles("Acetone");
    scored.verdict = {.tier = arise::filter::Tier::Active, .reasons = {}};
    scored.hmbc = arise::predict::HmbcScore{
        .score = 4.0,
        .explained = 1,
        .four_bond = 1,
        .unexplained = 1,
        .unknown = 1,
        .peaks =
            {
                {.verdict = arise::predict::HmbcVerdict::Explained, .bonds = 3},
                {.verdict = arise::predict::HmbcVerdict::FourBond, .bonds = 4},
                {.verdict = arise::predict::HmbcVerdict::Unexplained, .bonds = 1},
                {.verdict = arise::predict::HmbcVerdict::Unknown, .bonds = std::nullopt},
            },
    };
    ranking.candidates = {scored};
    const auto json = to_json(ranking);
    EXPECT_NE(json.find(R"("hmbc":{"score":4,"explained":1,"four_bond":1,"unexplained":1,)"
                        R"("unknown":1,"peaks":[{"verdict":"explained","bonds":3},)"
                        R"({"verdict":"four-bond","bonds":4},{"verdict":"unexplained","bonds":1},)"
                        R"({"verdict":"unknown","bonds":null}]},"combined":null})"),
              std::string::npos)
        << json;
    // No counted cross peak: no score.
    scored.hmbc->score = std::nullopt;
    ranking.candidates = {scored};
    EXPECT_NE(to_json(ranking).find(R"("hmbc":{"score":null,)"), std::string::npos);
}

TEST(PipelineJson, StructureListsAtomsAndBondsInSmilesOrder) {
    // PubChem's SMILES for acetonitrile (CID 6342, test_compounds.tsv) writes the methyl
    // carbon, then the nitrile carbon, then nitrogen: a single bond 0-1 and a triple bond 1-2.
    const auto molecule = arise::chem::parse_smiles(arise::test::compound_smiles("Acetonitrile"));
    ASSERT_TRUE(molecule.ok());
    EXPECT_EQ(arise::pipeline::structure_json(molecule.value()),
              R"({"atoms":["C","C","N"],"bonds":[[0,1,1],[1,2,3]]})");
}

TEST(PipelineJson, StructureNamesExplicitHydrogenAtoms) {
    // smiles_syntax_cases.tsv writes methane with explicit hydrogens, one hydrogen before the
    // carbon and three after it: the hydrogens are atoms of the graph (0, 2, 3, 4), each
    // single-bonded to carbon 1.
    const auto molecule =
        arise::chem::parse_smiles(arise::test::syntax_case("explicit hydrogen atoms on methane"));
    ASSERT_TRUE(molecule.ok());
    EXPECT_EQ(arise::pipeline::structure_json(molecule.value()),
              R"({"atoms":["H","C","H","H","H"],"bonds":[[0,1,1],[1,2,1],[1,3,1],[1,4,1]]})");
}

TEST(PipelineJson, EmptyRanking) {
    arise::pipeline::Ranking ranking;
    ranking.formula = "C2H6";
    EXPECT_EQ(to_json(ranking), R"({"formula":"C2H6","rows":0,"removed":[],"candidates":[]})");
}

}  // namespace
