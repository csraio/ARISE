#include "arise/io/pasted_peaks.hpp"

#include "arise/core/error.hpp"
#include "arise/core/units.hpp"
#include "arise/io/carbon_csv.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/peak_csv.hpp"

#include <gtest/gtest.h>

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace {

using arise::core::ErrorCode;
using arise::core::Ppm;
using arise::io::CarbonPeak;
using arise::io::CorrelationPeak;
using arise::io::DeptPeak;
using arise::io::kMaxCarbonShift;
using arise::io::kMaxProtonShift;
using arise::io::kMinCarbonShift;
using arise::io::kMinProtonShift;
using arise::io::ObservedPeak;
using arise::io::parse_carbon_csv;
using arise::io::parse_dept_csv;
using arise::io::parse_hmbc_csv;
using arise::io::parse_hsqc_csv;
using arise::io::parse_pasted_carbon;
using arise::io::parse_pasted_dept;
using arise::io::parse_pasted_hmbc;
using arise::io::parse_pasted_hsqc;
using arise::io::parse_pasted_protons;
using arise::io::parse_peak_csv;

// Asserts failure with the given code and that the message mentions every fragment.
template <typename Parser>
void expect_error(Parser parse, std::string_view text, ErrorCode code,
                  const std::vector<std::string>& fragments) {
    const auto result = parse(text);
    ASSERT_FALSE(result.ok()) << "accepted:\n" << text;
    EXPECT_EQ(result.error().code, code) << result.error().message;
    for (const auto& fragment : fragments) {
        EXPECT_NE(result.error().message.find(fragment), std::string::npos)
            << "message '" << result.error().message << "' lacks '" << fragment << "'";
    }
}

// Illustrative shifts, not measured data: only the text layout matters here.

// ---- 13C ------------------------------------------------------------------------

TEST(PastedCarbon, OneShiftPerLineInPastedOrder) {
    const auto result = parse_pasted_carbon("170.5\n29\n128.25\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<CarbonPeak> expected{
        {.shift = Ppm{170.5}, .intensity = std::nullopt},
        {.shift = Ppm{29.0}, .intensity = std::nullopt},
        {.shift = Ppm{128.25}, .intensity = std::nullopt},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedCarbon, ReadsAnIntensityAfterTabsSemicolonsOrSpaces) {
    const auto result = parse_pasted_carbon("170.5\t1200\n29;-3.5\n128.25   40\n77 \t 1e3\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<CarbonPeak> expected{
        {.shift = Ppm{170.5}, .intensity = 1200.0},
        {.shift = Ppm{29.0}, .intensity = -3.5},
        {.shift = Ppm{128.25}, .intensity = 40.0},
        {.shift = Ppm{77.0}, .intensity = 1000.0},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedCarbon, IntensityIsOptionalLineByLine) {
    const auto result = parse_pasted_carbon("170.5\t1200\n29\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<CarbonPeak> expected{
        {.shift = Ppm{170.5}, .intensity = 1200.0},
        {.shift = Ppm{29.0}, .intensity = std::nullopt},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedCarbon, GivesTheSamePeaksAsTheCsvReader) {
    const auto pasted = parse_pasted_carbon("170.5\t1200\n29\t-3.5\n128.25\t40\n");
    const auto csv = parse_carbon_csv("shift_ppm,intensity\n170.5,1200\n29,-3.5\n128.25,40\n");
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(csv.ok()) << csv.error().message;
    EXPECT_EQ(pasted.value(), csv.value());
}

TEST(PastedCarbon, SkipsBlankLinesCommentsAndSurroundingSpace) {
    const auto result = parse_pasted_carbon("\n  # peak table\n\n  170.5  \r\n\t29\t\r\n\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    ASSERT_EQ(result.value().size(), 2U);
    EXPECT_EQ(result.value()[0].shift, Ppm{170.5});
    EXPECT_EQ(result.value()[1].shift, Ppm{29.0});
}

TEST(PastedCarbon, LineNumbersCountEachLineEndOnce) {
    // CRLF is one line end, as are a lone LF and a lone CR.
    expect_error(parse_pasted_carbon, "29\r\n30\r\nabc\r\n", ErrorCode::ParseError, {"line 3"});
    expect_error(parse_pasted_carbon, "29\r30\rabc\r", ErrorCode::ParseError, {"line 3"});
    expect_error(parse_pasted_carbon, "29\n\r\nabc\n", ErrorCode::ParseError, {"line 3"});
}

TEST(PastedCarbon, AcceptsOldMacLineEnds) {
    const auto result = parse_pasted_carbon("170.5\r29\r");
    ASSERT_TRUE(result.ok()) << result.error().message;
    EXPECT_EQ(result.value().size(), 2U);
}

TEST(PastedCarbon, SkipsAHeaderOnTheFirstLineOnly) {
    const auto result = parse_pasted_carbon("ppm\tIntensity\n170.5\t1200\n29\t40\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    EXPECT_EQ(result.value().size(), 2U);
    // A header after blank lines and comments is still the first line that counts.
    EXPECT_TRUE(parse_pasted_carbon("\n# exported\nShift (ppm)\n29\n").ok());
    // A second text line is not a header.
    expect_error(parse_pasted_carbon, "ppm\n170.5\nppm\n", ErrorCode::ParseError, {"line 3"});
}

TEST(PastedCarbon, AFirstLineWithAnyNumberIsDataNotAHeader) {
    // "170.5 abc" has a number, so it is read as data and its second field fails.
    expect_error(parse_pasted_carbon, "170.5\tabc\n29\n", ErrorCode::ParseError, {"line 1"});
}

TEST(PastedCarbon, CommaDecimalsAreAnErrorNotTwoNumbers) {
    expect_error(parse_pasted_carbon, "170.5\n29,5\n", ErrorCode::ParseError, {"line 2"});
}

TEST(PastedCarbon, AMistypedFirstPeakIsAnErrorNotAHeader) {
    // Skipping it as a header would silently lose the peak.
    expect_error(parse_pasted_carbon, "29,5\n170.5\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_carbon, "-29x\n170.5\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_carbon, ".5ppm\n170.5\n", ErrorCode::ParseError, {"line 1"});
    // A first line without a letter is not a header either.
    expect_error(parse_pasted_carbon, "***\n170.5\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_carbon, "---\n170.5\n", ErrorCode::ParseError, {"line 1"});
}

TEST(PastedCarbon, AThirdColumnIsAnError) {
    // e.g. a peak-number column pasted along: refusing it beats guessing the columns.
    expect_error(parse_pasted_carbon, "1\t170.5\t1200\n", ErrorCode::ParseError, {"line 1"});
}

TEST(PastedCarbon, NoPeaksIsAnError) {
    expect_error(parse_pasted_carbon, "", ErrorCode::ParseError, {});
    expect_error(parse_pasted_carbon, "\n\n# nothing\n", ErrorCode::ParseError, {});
    expect_error(parse_pasted_carbon, "ppm\tIntensity\n", ErrorCode::ParseError, {});
}

TEST(PastedCarbon, ShiftLimitsAreTheCsvReadersLimits) {
    const auto edges = parse_pasted_carbon("-50\n300\n");
    ASSERT_TRUE(edges.ok()) << edges.error().message;
    EXPECT_EQ(edges.value()[0].shift, kMinCarbonShift);
    EXPECT_EQ(edges.value()[1].shift, kMaxCarbonShift);
    expect_error(parse_pasted_carbon, "29\n300.5\n", ErrorCode::OutOfRange, {"line 2"});
    expect_error(parse_pasted_carbon, "-50.5\n", ErrorCode::OutOfRange, {"line 1"});
}

TEST(PastedCarbon, NonNumbersAreParseErrors) {
    expect_error(parse_pasted_carbon, "29\nnan\n", ErrorCode::ParseError, {"line 2"});
    expect_error(parse_pasted_carbon, "29\n0x1A\n", ErrorCode::ParseError, {"line 2"});
    expect_error(parse_pasted_carbon, "29\n29 ppm\n", ErrorCode::ParseError, {"line 2"});
}

// ---- DEPT -----------------------------------------------------------------------

TEST(PastedDept, ReadsSignedIntensities) {
    const auto result = parse_pasted_dept("29\t-850\n128.25 1200\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<DeptPeak> expected{
        {.shift = Ppm{29.0}, .intensity = -850.0},
        {.shift = Ppm{128.25}, .intensity = 1200.0},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedDept, GivesTheSamePeaksAsTheCsvReader) {
    const auto pasted = parse_pasted_dept("29\t-850\n128.25\t1200\n");
    const auto csv = parse_dept_csv("shift_ppm,intensity\n29,-850\n128.25,1200\n");
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(csv.ok()) << csv.error().message;
    EXPECT_EQ(pasted.value(), csv.value());
}

TEST(PastedDept, EveryLineNeedsAnIntensity) {
    expect_error(parse_pasted_dept, "29\t-850\n128.25\n", ErrorCode::ParseError, {"line 2"});
}

TEST(PastedDept, ZeroIntensityIsOutOfRange) {
    // A zero has no phase, as in parse_dept_csv.
    expect_error(parse_pasted_dept, "29\t0\n", ErrorCode::OutOfRange, {"line 1"});
    expect_error(parse_pasted_dept, "29\t-0.0\n", ErrorCode::OutOfRange, {"line 1"});
}

TEST(PastedDept, ShiftLimitsAreTheCsvReadersLimits) {
    expect_error(parse_pasted_dept, "310\t1\n", ErrorCode::OutOfRange, {"line 1"});
}

TEST(PastedDept, NoPeaksIsAnEmptySpectrum) {
    for (const std::string_view text : {"", "\n# none\n", "ppm\tIntensity\n"}) {
        const auto result = parse_pasted_dept(text);
        ASSERT_TRUE(result.ok()) << result.error().message;
        EXPECT_TRUE(result.value().empty());
    }
}

TEST(PastedDept, AThirdColumnIsAnError) {
    expect_error(parse_pasted_dept, "29\t-850\t3\n", ErrorCode::ParseError, {"line 1"});
}

// ---- 1H ---------------------------------------------------------------------------

TEST(PastedProtons, ReadsShiftsAndOptionalProtonCounts) {
    const auto result = parse_pasted_protons("ppm\tH\n3.81\t3\n7.26\n1.25 6\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<ObservedPeak> expected{
        {.shift = Ppm{3.81}, .integral = 3.0},
        {.shift = Ppm{7.26}, .integral = std::nullopt},
        {.shift = Ppm{1.25}, .integral = 6.0},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedProtons, GivesTheSamePeaksAsTheCsvReader) {
    const auto pasted = parse_pasted_protons("3.81\t3\n7.26\t5\n");
    const auto csv = parse_peak_csv("shift_ppm,integral\n3.81,3\n7.26,5\n");
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(csv.ok()) << csv.error().message;
    EXPECT_EQ(pasted.value(), csv.value());
}

TEST(PastedProtons, LimitsAreTheCsvReadersLimits) {
    const auto edges = parse_pasted_protons("-10\n25\n");
    ASSERT_TRUE(edges.ok()) << edges.error().message;
    EXPECT_EQ(edges.value()[0].shift, kMinProtonShift);
    EXPECT_EQ(edges.value()[1].shift, kMaxProtonShift);
    expect_error(parse_pasted_protons, "3.8\n77.0\n", ErrorCode::OutOfRange, {"line 2"});
    expect_error(parse_pasted_protons, "3.8\t0\n", ErrorCode::OutOfRange, {"line 1"});
    expect_error(parse_pasted_protons, "3.8\t-2\n", ErrorCode::OutOfRange, {"line 1"});
}

TEST(PastedProtons, LayoutErrorsAreParseErrors) {
    expect_error(parse_pasted_protons, "3,8\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_protons, "3.8\t3\ts\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_protons, "", ErrorCode::ParseError, {});
}

// ---- HSQC -------------------------------------------------------------------------

TEST(PastedHsqc, ReadsA1HShiftThenA13CShiftThenAnOptionalIntensity) {
    const auto result = parse_pasted_hsqc("7.28\t128.4\n2.65 29.0 -0.8\n1.24;15.6\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<CorrelationPeak> expected{
        {.proton = Ppm{7.28}, .carbon = Ppm{128.4}, .intensity = std::nullopt},
        {.proton = Ppm{2.65}, .carbon = Ppm{29.0}, .intensity = -0.8},
        {.proton = Ppm{1.24}, .carbon = Ppm{15.6}, .intensity = std::nullopt},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedHsqc, GivesTheSamePeaksAsTheCsvReader) {
    const auto pasted = parse_pasted_hsqc("7.28\t128.4\t1.0\n2.65\t29.0\t-0.8\n");
    const auto csv = parse_hsqc_csv("h_ppm,c_ppm,intensity\n7.28,128.4,1.0\n2.65,29.0,-0.8\n");
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(csv.ok()) << csv.error().message;
    EXPECT_EQ(pasted.value(), csv.value());
}

TEST(PastedHsqc, SkipsAHeaderWhoseEveryFieldHasALetter) {
    // Nucleus names start with a digit ("1H"), so an HSQC header may too.
    for (const auto* header : {"1H\t13C", "H ppm; C ppm", "1H\t13C\tIntensity"}) {
        const auto result = parse_pasted_hsqc(std::string{header} + "\n7.28\t128.4\n");
        ASSERT_TRUE(result.ok()) << header << ": " << result.error().message;
        EXPECT_EQ(result.value().size(), 1U) << header;
    }
    // A first line with a field without a letter is data, so a mistyped peak is an error.
    expect_error(parse_pasted_hsqc, "7,28\t128.4\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_hsqc, "1H\t128.4\n7.28\t128.4\n", ErrorCode::ParseError, {"line 1"});
    // Only the first line may be a header.
    expect_error(parse_pasted_hsqc, "7.28\t128.4\n1H\t13C\n", ErrorCode::ParseError, {"line 2"});
}

TEST(PastedHsqc, LimitsAreTheCsvReadersLimits) {
    const auto edges = parse_pasted_hsqc("-10 -50\n25 300\n");
    ASSERT_TRUE(edges.ok()) << edges.error().message;
    EXPECT_EQ(edges.value()[0].proton, kMinProtonShift);
    EXPECT_EQ(edges.value()[0].carbon, kMinCarbonShift);
    EXPECT_EQ(edges.value()[1].proton, kMaxProtonShift);
    EXPECT_EQ(edges.value()[1].carbon, kMaxCarbonShift);
    expect_error(parse_pasted_hsqc, "7.28 310\n", ErrorCode::OutOfRange, {"line 1", "13C"});
    expect_error(parse_pasted_hsqc, "7.28 128.4 0\n", ErrorCode::OutOfRange,
                 {"line 1", "intensity"});
}

TEST(PastedHsqc, ShiftsInTheWrongOrderAreCaught) {
    // 128.4 is no 1H shift: the 13C shift was most likely pasted first.
    expect_error(parse_pasted_hsqc, "128.4\t7.28\n", ErrorCode::OutOfRange,
                 {"line 1", "128.4", "1H shift first"});
}

TEST(PastedHsqc, LayoutErrorsAreParseErrors) {
    expect_error(parse_pasted_hsqc, "7.28\n", ErrorCode::ParseError,
                 {"line 1", "a 1H shift and a 13C shift"});
    expect_error(parse_pasted_hsqc, "7.28 128.4 1 2\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_hsqc, "7.28 128,4\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_hsqc, "7.28 abc\n", ErrorCode::ParseError, {"line 1", "abc"});
}

TEST(PastedHsqc, NoPeaksIsAnError) {
    expect_error(parse_pasted_hsqc, "", ErrorCode::ParseError, {"no HSQC cross peaks"});
    expect_error(parse_pasted_hsqc, "# none\n\n", ErrorCode::ParseError, {"no HSQC cross peaks"});
}

// ---- HMBC -------------------------------------------------------------------------

TEST(PastedHmbc, ReadsA1HShiftThenA13CShiftThenAnOptionalIntensity) {
    const auto result = parse_pasted_hmbc("7.28\t128.4\n2.65 29.0 -0.8\n1.24;15.6\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    const std::vector<CorrelationPeak> expected{
        {.proton = Ppm{7.28}, .carbon = Ppm{128.4}, .intensity = std::nullopt},
        {.proton = Ppm{2.65}, .carbon = Ppm{29.0}, .intensity = -0.8},
        {.proton = Ppm{1.24}, .carbon = Ppm{15.6}, .intensity = std::nullopt},
    };
    EXPECT_EQ(result.value(), expected);
}

TEST(PastedHmbc, GivesTheSamePeaksAsTheCsvReader) {
    const auto pasted = parse_pasted_hmbc("7.28\t128.4\t0\n2.65\t29.0\t-0.8\n");
    const auto csv = parse_hmbc_csv("h_ppm,c_ppm,intensity\n7.28,128.4,0\n2.65,29.0,-0.8\n");
    ASSERT_TRUE(pasted.ok()) << pasted.error().message;
    ASSERT_TRUE(csv.ok()) << csv.error().message;
    EXPECT_EQ(pasted.value(), csv.value());
}

TEST(PastedHmbc, AZeroIntensityIsAllowedSinceItsSignIsNotUsed) {
    const auto result = parse_pasted_hmbc("7.28 128.4 0\n");
    ASSERT_TRUE(result.ok()) << result.error().message;
    EXPECT_EQ(result.value()[0].intensity, 0.0);
}

TEST(PastedHmbc, SkipsAHeaderWhoseEveryFieldHasALetter) {
    for (const auto* header : {"1H\t13C", "H ppm; C ppm", "1H\t13C\tIntensity"}) {
        const auto result = parse_pasted_hmbc(std::string{header} + "\n7.28\t128.4\n");
        ASSERT_TRUE(result.ok()) << header << ": " << result.error().message;
        EXPECT_EQ(result.value().size(), 1U) << header;
    }
    expect_error(parse_pasted_hmbc, "7,28\t128.4\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_hmbc, "7.28\t128.4\n1H\t13C\n", ErrorCode::ParseError, {"line 2"});
}

TEST(PastedHmbc, LimitsAreTheCsvReadersLimits) {
    const auto edges = parse_pasted_hmbc("-10 -50\n25 300\n");
    ASSERT_TRUE(edges.ok()) << edges.error().message;
    EXPECT_EQ(edges.value()[0].proton, kMinProtonShift);
    EXPECT_EQ(edges.value()[1].carbon, kMaxCarbonShift);
    expect_error(parse_pasted_hmbc, "7.28 310\n", ErrorCode::OutOfRange, {"line 1", "13C"});
    expect_error(parse_pasted_hmbc, "128.4\t7.28\n", ErrorCode::OutOfRange,
                 {"line 1", "128.4", "1H shift first"});
}

TEST(PastedHmbc, LayoutErrorsAreParseErrors) {
    expect_error(parse_pasted_hmbc, "7.28\n", ErrorCode::ParseError,
                 {"line 1", "a 1H shift and a 13C shift"});
    expect_error(parse_pasted_hmbc, "7.28 128.4 1 2\n", ErrorCode::ParseError, {"line 1"});
    expect_error(parse_pasted_hmbc, "7.28 abc\n", ErrorCode::ParseError, {"line 1", "abc"});
}

TEST(PastedHmbc, NoPeaksIsAnError) {
    expect_error(parse_pasted_hmbc, "", ErrorCode::ParseError, {"no HMBC cross peaks"});
    expect_error(parse_pasted_hmbc, "# none\n\n", ErrorCode::ParseError, {"no HMBC cross peaks"});
}

}  // namespace
