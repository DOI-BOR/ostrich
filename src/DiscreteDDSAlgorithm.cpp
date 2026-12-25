/**************************************************************************************************************************************************************

Discrete Dynamically Dimensioned Search (DDDS) algorithm. A variant of the DDS algorithm of Tolson and Shoemaker (2007), Water Resources Research, intended for
discrete-valued decision variables. Each perturbation is forced to change the value of a decision variable by at least one unit.

The random initialization samples are independent and are solved together using the shared, asynchronous MPI work-farming functionality provided by the
Algorithm base class. The main search loop is inherently sequential, as each candidate is generated from the current best solution.

Original implementation by L. Shawn Matott (2011).

**************************************************************************************************************************************************************/

// Include the class header
#include "DiscreteDDSAlgorithm.h"

// Include custom classes
#include "WriteUtility2.h"                                              // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <algorithm>                                                    // std::clamp, std::max and std::min
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for the checkpoint file
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants


/**************************************************************************************************************************************************************
Checkpoint constants

The search is a single step, so there is one checkpoint file, OstDddsSearch_0.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that a restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();   // Objective of an alternative that has not been solved
constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr int kSearch = 0;                                              // Number of the only step
constexpr std::string_view kCheckpointStem = "OstDddsSearch_";          // Stem of the checkpoint file name
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file name
constexpr std::string_view kCheckpointHeader = "OstrichDddsCheckpoint";  // First keyword of the checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of a search.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int search) {
    return NumberedFilePath(kCheckpointStem, search, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(DddsCheckpointStatus status) {
    switch (status) {
        case DddsCheckpointStatus::Pending: return "pending";
        case DddsCheckpointStatus::Evaluated: return "evaluated";
        case DddsCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file. The section starts on a new line, in case an interrupted update left a partial line at the end of the file. A
checkpoint is not required to continue the search, so a failure is logged and the search carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before any model is solved
    std::ofstream file(CheckpointPath(kSearch), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the Discrete DDS checkpoint {}", CheckpointPath(kSearch).string()).c_str());
        return false;
    }
    return true;
}

} // namespace

/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. All parameters are assigned default values and then the user input file is checked for overriding values. Values are read from
the BeginDiscreteDDSAlg group.
**************************************************************************************************************************************************************/
DiscreteDDSAlgorithm::DiscreteDDSAlgorithm() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    char beginToken[DEF_STR_SZ];
    char endToken[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    // Read DDS information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile == NULL) {
        FileOpenFailure("DiscreteDDSAlgorithm::CTOR", inputFilename);
    }

    // Set the section headings
    strcpy(beginToken, "BeginDiscreteDDSAlg");
    strcpy(endToken, "EndDiscreteDDSAlg");

    // Identify the Discrete DDS block within the file
    if (CheckToken(pFile, beginToken, inputFilename) == true) {
        // Identify the end of the algorithm parameter block
        FindToken(pFile, endToken, inputFilename);
        rewind(pFile);

        // Import data starting from the beginning of the block
        FindToken(pFile, beginToken, inputFilename);
        line = GetNxtDataLine(pFile, inputFilename);

        while (strstr(line, endToken) == NULL) {

            if (strstr(line, "PerturbationValue") != NULL) {
                // Set the perturbation value
                sscanf(line, "%s %lf", tmp, &m_r_val);
            }
            else if (strstr(line, "MaxIterations") != NULL) {
                // Set the maximum number of evaluations
                sscanf(line, "%s %d", tmp, &m_MaxIter);
            }
            else if (strstr(line, "UseInitialParamValues") != NULL) {
                // Start from the initial parameter values
                m_UserSuppliedInit = true;
            }
            else if (strstr(line, "UseRandomParamValues") != NULL) {
                // Start from random parameter values
                m_UserSuppliedInit = false;
            }

            // Get the next line
            line = GetNxtDataLine(pFile, inputFilename);
        }
    }
    else {
        // The Discrete DDS algorithm has been specified but there is no input block. Log an error.
        LogError(ERR_FILE_IO, "Using default Discrete DDS algorithm setup.");
    }

    fclose(pFile);

    // Validate the configuration
    if ((m_r_val < 0) || (m_r_val > 1)) {
        LogError(ERR_FILE_IO, "Bad Perturbation value specified for Discrete DDS Algorithm");
        ExitProgram(1);
    }
    if (m_MaxIter < 1) {
        LogError(ERR_FILE_IO, "Maximum Discrete DDS Algorithm iterations must be >0");
        ExitProgram(1);
    }

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the algorithm and it's member variables
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets a parameter set into the parameter group so that it is reflected in the log/model state.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::SetParameterGroup(std::vector<double> parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
ApplyParameterGroup()

Sets a parameter set into the parameter group and returns the values as stored by the group. Integer parameters are rounded to the nearest integer, so the
values that are solved, recorded, and perturbed are the same. The pre-refactor algorithm achieved this by writing each candidate into the parameter group
before the model was executed.
**************************************************************************************************************************************************************/
std::vector<double> DiscreteDDSAlgorithm::ApplyParameterGroup(std::vector<double> parameters) {

    SetParameterGroup(parameters);

    std::vector<double> applied;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        applied.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetEstimatedValueTransformed());
    }

    return applied;
}

/**************************************************************************************************************************************************************
PerturbParam()

Generates a neighboring decision variable value for a single decision variable being perturbed by the Discrete DDS algorithm. The value is perturbed using a
normal distribution with a standard deviation of r times the parameter range. Since the decision variables are assumed to be discrete-valued, the new value
must differ from the current best by at least one unit. The new value respects the parameter bounds, using reflection at the bounds.
**************************************************************************************************************************************************************/
double DiscreteDDSAlgorithm::PerturbParam(double x_best, ParameterABC* pParam) {

    double x_max = pParam->GetUpperBoundTransformed();
    double x_min = pParam->GetLowerBoundTransformed();

    double x_new = x_best + GaussRandom() * m_r_val * (x_max - x_min);

    // Check that a discrete change has been made. Values are compared after rounding to the nearest integer, consistent with the rounding applied by
    // the parameter group, so that the shift below always changes the value by one unit.
    if (floor(x_new + 0.5) == floor(x_best + 0.5)) {
        if (x_new < x_best) x_new = x_new - 1.00; // decrement
        else x_new = x_new + 1.00;                // increment
        m_nCorr++;
    }

    // If the new value is outside of the bounds, reflect it back inside
    if (x_new < x_min) {
        x_new = x_min + (x_min - x_new);

        // If the reflection goes past x_max then the value should be x_min, since without reflection the approach goes well past the lower bound. This
        // keeps x close to the lower bound when x_best is close to the lower bound.
        if (x_new > x_max) { x_new = x_min; }
    }
    else if (x_new > x_max) {
        x_new = x_max - (x_new - x_max);

        if (x_new < x_min) { x_new = x_max; }
    }

    return x_new;
}

/**************************************************************************************************************************************************************
CreateInitialSamples()

Creates the samples that initialize the search.
These are the initial parameter values if UseInitialParamValues is set, and uniform random samples otherwise.
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> DiscreteDDSAlgorithm::CreateInitialSamples(void) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<std::vector<double>> startingPoints;                    // User-supplied starting points
    int numberOfSamples = 1;                                            // Number of evaluations used for initialization

    if (m_UserSuppliedInit) {
        // Start from the initial parameter values
        std::vector<double> initialValues;
        for (int k = 0; k < numberOfParameters; k++) {
            initialValues.push_back(m_pParamGroup->GetParamPtr(k)->GetInitialValueTransformed());
        }
        startingPoints.push_back(initialValues);
    }
    else {
        // Standard random initialization. Calculate the number of evaluations to use for random sampling.
        numberOfSamples = std::max(5, static_cast<int>(0.005 * m_MaxIter));
        if (numberOfSamples >= m_MaxIter) {
            numberOfSamples = 1;
        }
    }

    // Create the samples in order, so that the random numbers are drawn in a repeatable order
    std::vector<std::vector<double>> samples;
    for (int entrySample = 0; entrySample < numberOfSamples; entrySample++) {
        std::vector<double> sample;
        if (entrySample < static_cast<int>(startingPoints.size())) {
            // Use the next starting point
            sample = startingPoints[entrySample];
        }
        else {
            // Place every parameter at a uniformly random point within its range
            for (int k = 0; k < numberOfParameters; k++) {
                ParameterABC* pParam = m_pParamGroup->GetParamPtr(k);
                const double range = pParam->GetUpperBoundTransformed() - pParam->GetLowerBoundTransformed();
                sample.push_back(pParam->GetLowerBoundTransformed() + UniformRandom() * range);
            }
        }

        // Keep the values as they will be solved
        samples.push_back(ApplyParameterGroup(sample));
    }

    // Return the samples to the calling function
    return samples;
}

/**************************************************************************************************************************************************************
GenerateCandidate()

Generates the candidate of an evaluation by perturbing a randomly selected subset of the parameters of the current best solution. The probability that a
parameter is selected decreases as the budget is used, and is recorded in OstDDSPn.txt.
**************************************************************************************************************************************************************/
std::vector<double> DiscreteDDSAlgorithm::GenerateCandidate(int evaluation) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Determine the probability that a decision variable is selected as a neighbor. The initialization is not part of the perturbation budget.
    const int recordNumber = evaluation - m_InitFunctEvals;
    const double Pn = 1.0 - log(double(recordNumber)) / log(double(m_MaxIter - m_InitFunctEvals));

    // Record the probability
    if (FILE* pPnFile = fopen("OstDDSPn.txt", "a")) {
        fprintf(pPnFile, "%04d  %E\n", recordNumber, Pn);
        fclose(pPnFile);
    }

    // Define the candidate initially as the current best solution
    std::vector<double> candidate = m_BestAlternative;

    // Randomly select decision variables in the neighborhood to perturb
    int dvnCount = 0;
    for (int k = 0; k < numberOfParameters; k++) {
        if (UniformRandom() < Pn) {
            dvnCount++;
            candidate[k] = PerturbParam(m_BestAlternative[k], m_pParamGroup->GetParamPtr(k));
        }
    }

    // If no decision variables were selected at random, select one. The index is clamped because the random number can be exactly zero.
    if (dvnCount == 0) {
        int dv = (int)(ceil((double)(numberOfParameters) * UniformRandom())) - 1;
        dv = std::clamp(dv, 0, numberOfParameters - 1);
        candidate[dv] = PerturbParam(m_BestAlternative[dv], m_pParamGroup->GetParamPtr(dv));
    }

    // Return the candidate as it will be solved
    return ApplyParameterGroup(candidate);
}

/**************************************************************************************************************************************************************
EvaluateCandidates()

Checkpoints the candidates, solves them together, and processes the results in the order the candidates were generated. A candidate that is no worse than the
current best replaces it and is recorded. If checkRecords is true, which is used when interrupted candidates are solved again, an evaluation that was already
recorded before the interruption is not recorded twice.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::EvaluateCandidates(bool checkRecords) {

    // Checkpoint the candidates, so that they can be solved again if the search is interrupted
    WriteCheckpointCandidates();

    // Solve every candidate. Solves found in the cache are not repeated if caching is enabled.
    std::vector<double> objectives(m_Candidates.size(), kInfinity);
    ManageSingleObjectiveIterations(m_Candidates, 0, m_pParamGroup->GetNumParams(), objectives);

    // Process the results in order
    for (std::size_t entryCandidate = 0; entryCandidate < m_Candidates.size(); entryCandidate++) {
        m_CurIter++;

        // The first evaluation is always accepted. Afterwards, a candidate must be no worse than the current best.
        if (m_BestAlternative.empty() || objectives[entryCandidate] <= m_BestObjective) {
            m_BestObjective = objectives[entryCandidate];
            m_BestAlternative = m_Candidates[entryCandidate];

            // Record the improvement, unless it was recorded before the search was interrupted
            if (!checkRecords || !IsIterationRecorded(m_CurIter)) {
                SetParameterGroup(m_BestAlternative);
                WriteRecord2(m_CurIter, m_BestObjective, (double)std::max(0, m_MaxIter - m_CurIter), m_pObsGroup, m_pObjFunc, m_pParamGroup);
            }
        }
    }

    // Checkpoint the results, which marks the candidates as finished
    WriteCheckpointResults(objectives);
    m_Candidates.clear();
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if the checkpoint file of a Discrete DDS search is in the working directory.
**************************************************************************************************************************************************************/
bool DiscreteDDSAlgorithm::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the name of the checkpoint file, OstDddsSearch_0.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string DiscreteDDSAlgorithm::CheckpointFilePattern(void) {
    return std::format("{}{}{}", kCheckpointStem, kSearch, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Writes the settings of the analysis, the parameters with their bounds, and the state of the search. This is written once when the search starts, which creates
the file, and once each time the search is resumed. When reading, the last pending section replaces the state built up before it. The section ends with
EndPending; a section without it is ignored.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteCheckpointPending(void) {

    // A new file starts by identifying the file format and the step
    std::string text;
    if (!CheckpointsExist()) {
        text += std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
        text += std::format("Search {}\n", kSearch);
    }
    text += "BeginPending\n";

    // Settings of the analysis, using the same keywords as the input file
    text += std::format("MaxIterations {}\n", m_MaxIter);
    text += std::format("PerturbationValue {}\n", m_r_val);

    // Gather the parameter names and their bounds, in the order used by the candidates
    std::string names;                                                  // Names, each preceded by a space
    std::vector<double> lowerBounds;                                    // Lower bounds, in the transformed space of the candidates
    std::vector<double> upperBounds;                                    // Upper bounds, in the transformed space of the candidates
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        // Add the parameter's name and bounds
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
        names += std::format(" {}", parameter->GetName());
        lowerBounds.push_back(parameter->GetLowerBoundTransformed());
        upperBounds.push_back(parameter->GetUpperBoundTransformed());
    }

    // Write the parameters and their bounds
    text += "Parameters" + names + "\n";
    text += "LowerBounds " + FormatRoundTrip(lowerBounds) + "\n";
    text += "UpperBounds " + FormatRoundTrip(upperBounds) + "\n";

    // State of the search
    text += std::format("InitEvaluations {}\n", m_InitFunctEvals);
    text += std::format("Evaluations {}\n", m_CurIter);
    text += std::format("DiscreteCorrections {}\n", m_nCorr);

    // Best solution, which is empty before the first evaluation (no space is written after the keyword then)
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative" + std::string(m_BestAlternative.empty() ? "" : " ") + FormatRoundTrip(m_BestAlternative) + "\n";
    text += "EndPending\n";
    AppendToCheckpoint(text);

    // The search is under way, so it is no longer marked as finished
    m_bCheckpointEvaluated = false;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointCandidates()

Appends the candidates that are about to be solved. The section is numbered with the evaluation of its first candidate.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteCheckpointCandidates(void) {

    // Number the section by its first evaluation
    std::string text = std::format("BeginCandidates {}\n", m_CurIter + 1);

    // Corrections are counted when candidates are generated, so the count belongs with them
    text += std::format("DiscreteCorrections {}\n", m_nCorr);

    // Write each candidate on its own line, identified by its index in the set
    for (std::size_t entryCandidate = 0; entryCandidate < m_Candidates.size(); entryCandidate++) {
        text += std::format("Candidate {} {}\n", entryCandidate, FormatRoundTrip(m_Candidates[entryCandidate]));
    }

    // Close the section, which marks the candidates as usable
    text += "EndCandidates\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the objectives of the candidates, once they have been solved and recorded. The best solution is not written, since it follows from the objectives.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteCheckpointResults(const std::vector<double>& objectives) {

    // Number the section by its first evaluation, to match the candidates. The evaluations have already been counted.
    std::string text = std::format("BeginResults {}\n", m_CurIter - static_cast<int>(objectives.size()) + 1);

    // Write each objective on its own line, identified by the index of its candidate
    for (std::size_t entryCandidate = 0; entryCandidate < objectives.size(); entryCandidate++) {
        text += std::format("Objective {} {}\n", entryCandidate, objectives[entryCandidate]);
    }

    // Close the section, which marks the candidates as finished
    text += "EndResults\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the final result of the search, once the search has ended and been recorded.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteCheckpointEvaluated(void) {

    // The best solution is written for the reader's benefit; when resuming it is rebuilt from the results
    std::string text = "BeginEvaluated\n";
    text += std::format("Evaluations {}\n", m_CurIter);
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative " + FormatRoundTrip(m_BestAlternative) + "\n";
    text += "EndEvaluated\n";

    // Remember that the result is in the file
    m_bCheckpointEvaluated = AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker, once the analysis has ended.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint("Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of the checkpoint file, given the values that follow its keyword, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, DddsCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Lines holding one value per parameter. The best solution is empty before the first evaluation.
    if (key == "LowerBounds" || key == "UpperBounds" || key == "BestAlternative") {
        std::optional<std::vector<double>> vector = ParseDoubles(values);
        if (!vector) { return false; }

        // Store the values in the matching field
        if (key == "LowerBounds") { checkpoint.lowerBounds = std::move(*vector); }
        else if (key == "UpperBounds") { checkpoint.upperBounds = std::move(*vector); }
        else { checkpoint.bestAlternative = std::move(*vector); }
        return true;
    }

    // All other lines hold a single number
    const std::optional<double> value = values.empty() ? std::nullopt : ParseDouble(values[0]);
    if (!value) { return false; }

    // Settings of the analysis
    if (key == "MaxIterations") { checkpoint.maxIterations = static_cast<int>(*value); }
    else if (key == "PerturbationValue") { checkpoint.perturbation = *value; }

    // State of the search
    else if (key == "InitEvaluations") { checkpoint.initEvaluations = static_cast<int>(*value); }
    else if (key == "Evaluations") { checkpoint.evaluations = static_cast<int>(*value); }
    else if (key == "DiscreteCorrections") { checkpoint.discreteCorrections = static_cast<int>(*value); }
    else if (key == "BestObjective") { checkpoint.bestObjective = *value; }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
IsNextIndex()

Returns true if the first value is the expected index. Candidates and objectives are written in order, so each index must follow the one before it.
**************************************************************************************************************************************************************/
bool IsNextIndex(std::span<const std::string> values, std::size_t expected) {
    return !values.empty() && ParseInt(values[0]) == static_cast<int>(expected);
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads a checkpoint file and rebuilds the state of the search by replaying its sections in order. Returns nothing if the file is not a checkpoint of this
version, has no complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored.
**************************************************************************************************************************************************************/
std::optional<DddsCheckpoint> DiscreteDDSAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file
    enum class Section { None, Pending, Candidates, Results, Evaluated };

    // The checkpoint being rebuilt, and the values of the section being read. The values are discarded if the section is never closed.
    DddsCheckpoint checkpoint;                                          // State after the last complete section
    DddsCheckpoint pending;                                             // Pending section being read
    std::vector<std::vector<double>> candidates;                        // Candidates being read
    std::vector<double> objectives;                                     // Objectives being read

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    int version = 0;                                                    // Version of the file format
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed
    std::optional<int> firstEvaluation;                                 // Evaluation number of the current candidates or results section
    int discreteCorrections = 0;                                        // Discrete corrections of the candidates being read

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == kCheckpointHeader) {
            version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending") {
            section = Section::Pending;
            pending = DddsCheckpoint{};
            valid = true;
        } else if (key == "BeginCandidates" || key == "BeginResults") {
            section = (key == "BeginCandidates") ? Section::Candidates : Section::Results;
            firstEvaluation = values.empty() ? std::nullopt : ParseInt(values[0]);
            candidates.clear();
            objectives.clear();
            valid = true;
        } else if (key == "BeginEvaluated") {
            section = Section::Evaluated;                               // The result is rebuilt from the objectives, so its lines are not needed
            valid = true;

        // End of the pending section, which replaces the state built up so far
        } else if (key == "EndPending" && section == Section::Pending) {
            if (!valid) { return std::nullopt; }
            checkpoint = std::move(pending);
            started = true;
            section = Section::None;

        // End of the candidates, which are now waiting for their results
        } else if (key == "EndCandidates" && section == Section::Candidates) {
            if (!started || !valid || firstEvaluation != checkpoint.evaluations + 1) { return std::nullopt; }
            checkpoint.candidates = candidates;
            checkpoint.discreteCorrections = discreteCorrections;
            section = Section::None;

        // End of the results. There must be one objective for every waiting candidate.
        } else if (key == "EndResults" && section == Section::Results) {
            if (!valid || firstEvaluation != checkpoint.evaluations + 1 || objectives.size() != checkpoint.candidates.size()) { return std::nullopt; }

            // Replay the results, using the same rule as EvaluateCandidates()
            for (std::size_t entryCandidate = 0; entryCandidate < objectives.size(); entryCandidate++) {
                if (checkpoint.bestAlternative.empty() || objectives[entryCandidate] <= checkpoint.bestObjective) {
                    checkpoint.bestObjective = objectives[entryCandidate];
                    checkpoint.bestAlternative = checkpoint.candidates[entryCandidate];
                }
                checkpoint.evaluations++;
            }

            // The candidates are finished
            checkpoint.candidates.clear();
            section = Section::None;

        // End of the search, followed by the completion marker
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            checkpoint.status = DddsCheckpointStatus::Evaluated;
            section = Section::None;
        } else if (key == "Complete" && section == Section::None) {
            // The marker only counts after the final result
            if (checkpoint.status == DddsCheckpointStatus::Evaluated) { checkpoint.status = DddsCheckpointStatus::Complete; }

        // Values of the pending section
        } else if (section == Section::Pending) {
            valid = valid && ReadPendingValue(key, values, pending);

        // Values of the candidates section
        } else if (section == Section::Candidates) {
            if (key == "DiscreteCorrections") {
                // Count of corrections, including those made for these candidates
                const std::optional<int> count = values.empty() ? std::nullopt : ParseInt(values[0]);
                discreteCorrections = count.value_or(0);
                valid = valid && count.has_value();
                continue;
            }

            // Each candidate has its index, then one value per parameter
            const bool indexed = key == "Candidate" && IsNextIndex(values, candidates.size());
            std::optional<std::vector<double>> candidate = indexed ? ParseDoubles(values.subspan(1)) : std::nullopt;
            valid = valid && candidate && candidate->size() == checkpoint.parameterNames.size();
            if (valid) { candidates.push_back(std::move(*candidate)); }

        // Values of the results section
        } else if (section == Section::Results) {
            // Each objective has the index of its candidate, then its value
            const bool indexed = key == "Objective" && values.size() == 2 && IsNextIndex(values, objectives.size());
            const std::optional<double> objective = indexed ? ParseDouble(values[1]) : std::nullopt;
            valid = valid && objective.has_value();
            if (valid) { objectives.push_back(*objective); }
        }

        // Any other line is part of the final result, or was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (version != kCheckpointVersion || !started) { return std::nullopt; }

    // The bounds and the best solution must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.lowerBounds.size() != numberOfParameters || checkpoint.upperBounds.size() != numberOfParameters ||
        (!checkpoint.bestAlternative.empty() && checkpoint.bestAlternative.size() != numberOfParameters)) {
        return std::nullopt;
    }

    // Return the checkpoint to the calling function
    checkpoint.file = path;
    checkpoint.version = version;
    return checkpoint;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output files are started and the initialization samples are created and checkpointed. The samples are solved by Optimize().
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("DiscreteDDSAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Start the file that records the probability of perturbing each decision variable
    if (FILE* pPnFile = fopen("OstDDSPn.txt", "w")) {
        fprintf(pPnFile, "EVAL  Pn\n");
        fclose(pPnFile);
    }

    // Create the initialization samples
    m_Candidates = CreateInitialSamples();
    m_InitFunctEvals = static_cast<int>(m_Candidates.size());

    // Some of the budget must remain for the main loop
    if (m_InitFunctEvals >= m_MaxIter) {
        LogError(ERR_FILE_IO, "DiscreteDDSAlgorithm: # of Initialization samples >= Max # func evaluations");
        ExitProgram(1);
    }

    // Checkpoint the start of the search
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- Algorithm settings take their values from the current input file. The perturbation probability follows the current budget, so raising MaxIterations widens
  the search again.
- If the parameter bounds changed, the interrupted candidates are moved inside the new bounds. If the best solution is outside them, it is moved inside and
  solved again before the search continues, in place of any interrupted candidates.
Nothing is written to the checkpoint if there is nothing left to solve.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::RestoreCheckpoint(DddsCheckpoint checkpoint) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} after evaluation {} ({})", checkpoint.file.filename().string(), checkpoint.evaluations,
                             CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, for the candidates to have the same meaning
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (checkpoint.maxIterations != m_MaxIter) {
        note(std::format("MaxIterations changed from {} to {}", checkpoint.maxIterations, m_MaxIter));
    }
    if (checkpoint.perturbation != m_r_val) {
        note(std::format("PerturbationValue changed from {} to {}", checkpoint.perturbation, m_r_val));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_InitFunctEvals = checkpoint.initEvaluations;
    m_CurIter = checkpoint.evaluations;
    m_nCorr = checkpoint.discreteCorrections;
    m_BestObjective = checkpoint.bestObjective;
    m_BestAlternative = std::move(checkpoint.bestAlternative);
    m_Candidates = std::move(checkpoint.candidates);

    // If the search stopped before its first candidates were checkpointed, create the initialization samples now
    if (m_CurIter == 0 && m_Candidates.empty()) {
        m_Candidates = CreateInitialSamples();
        m_InitFunctEvals = static_cast<int>(m_Candidates.size());
    }

    // If the budget was lowered, drop the interrupted candidates that no longer fit within it
    const std::size_t remaining = std::max(0, m_MaxIter - m_CurIter);
    if (m_Candidates.size() > remaining) {
        m_Candidates.resize(remaining);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    bool boundsChanged = false;                                         // true if any parameter's bounds changed
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        // Get the current bounds of the parameter
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
        const double lower = parameter->GetLowerBoundTransformed();
        const double upper = parameter->GetUpperBoundTransformed();

        // Report each parameter whose bounds changed
        if (lower != checkpoint.lowerBounds[entryParameter] || upper != checkpoint.upperBounds[entryParameter]) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.parameterNames[entryParameter],
                             checkpoint.lowerBounds[entryParameter], checkpoint.upperBounds[entryParameter], lower, upper));
        }
    }

    if (boundsChanged) {
        // Returns a copy of a parameter set, moved inside the current bounds
        const auto clampToBounds = [&](std::vector<double> values) {
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
                values[entryParameter] = std::clamp(values[entryParameter], parameter->GetLowerBoundTransformed(), parameter->GetUpperBoundTransformed());
            }
            return values;
        };

        // Move the interrupted candidates inside the bounds
        for (std::vector<double>& candidate : m_Candidates) {
            candidate = ApplyParameterGroup(clampToBounds(candidate));
        }

        // A best solution that has to move was never solved at its new position, so it is solved again as the next evaluation
        if (!m_BestAlternative.empty() && clampToBounds(m_BestAlternative) != m_BestAlternative) {
            m_Candidates = { ApplyParameterGroup(clampToBounds(m_BestAlternative)) };
            m_BestAlternative.clear();
            m_BestObjective = kInfinity;
            note("The previous best solution is outside the new bounds. It was moved inside them and will be solved again");
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the search resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedEvaluation = m_CurIter;
    m_ResumedStatus = checkpoint.status;
    m_ResumedCandidates = static_cast<int>(m_Candidates.size());
    m_bCheckpointEvaluated = (checkpoint.status != DddsCheckpointStatus::Pending);
    m_bCheckpointComplete = (checkpoint.status == DddsCheckpointStatus::Complete);

    // Checkpoint the reconciled state, if the search continues
    if (!m_Candidates.empty() || m_CurIter < m_MaxIter) {
        WriteCheckpointPending();
    }
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using Discrete DDS.

The search is checkpointed before and after each set of candidates is solved. When warm starting, the previous model solves are loaded into the cache, the
search is rebuilt from the checkpoint, and candidates that were interrupted are solved before the search continues. The cache is only checked if caching is
enabled in the input file; otherwise the interrupted candidates are solved again.

The checkpoint file is never deleted. A new analysis (without warm start) stops with an error if a checkpoint file from a previous analysis is present, so that
it is neither overwritten nor mistaken for the checkpoint of the new analysis.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<DddsCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadCheckpointFile(CheckpointPath(kSearch));
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable Discrete DDS checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("A checkpoint file from a previous Discrete DDS analysis ({}) was found in {}. To resume that analysis, set OstrichWarmStart to "
                                  "yes. To start a new analysis, move or delete this file first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Restore the previous search, or start a new one. Either leaves the first candidates to solve in m_Candidates.
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }

    // Solve the initialization samples of a new search, or the interrupted candidates of a resumed search
    if (!m_Candidates.empty()) {
        const int solvesBefore = m_NumSolves;
        EvaluateCandidates(m_bResumed);

        // Count the solves that were needed to finish the interrupted candidates, for the ending metrics
        if (m_bResumed) { m_ResumedSolves = m_NumSolves - solvesBefore; }
    }

    // Main loop. A finished search that was resumed without a larger budget goes straight past it.
    while (m_CurIter < m_MaxIter) {
        // Generate a candidate from the current best solution, then solve it and update the best solution
        m_Candidates = { GenerateCandidate(m_CurIter + 1) };
        EvaluateCandidates(false);
    }

    // Record the final state of the search, if it was not already recorded by the last evaluation
    if (!m_bCheckpointEvaluated) {
        if (!IsIterationRecorded(m_CurIter)) {
            SetParameterGroup(m_BestAlternative);
            WriteRecord2(m_CurIter, m_BestObjective, 0.00, m_pObsGroup, m_pObjFunc, m_pParamGroup);
        }
        WriteCheckpointEvaluated();
    }

    // Mark the checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further evaluations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Max Iterations          : %d\n", m_MaxIter);
    fprintf(pFile, "Perturbation Value      : %lf\n", m_r_val);
    fprintf(pFile, "Initialization          : ");
    if (m_UserSuppliedInit) { fprintf(pFile, "Initial Parameter Values\n"); }
    else { fprintf(pFile, "Random Parameter Values\n"); }

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Trials Remaining\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void DiscreteDDSAlgorithm::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    SetParameterGroup(m_BestAlternative);
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Discretely Dynamically-Dimensioned Search Algorithm (DDDS)\n");
    fprintf(pFile, "Desired Convergence Val : N/A\n");
    fprintf(pFile, "Actual Convergence Val  : N/A\n");
    fprintf(pFile, "Max Generations         : %d\n", m_MaxIter);
    fprintf(pFile, "Actual Generations      : %d\n", m_CurIter);
    fprintf(pFile, "Peterbation Value       : %lf\n", m_r_val);
    fprintf(pFile, "Num. Discrete Corrections : %d\n", m_nCorr);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Evaluation the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed after evaluation {} ({})\n", m_ResumedEvaluation, CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish the interrupted candidates. Fewer than the number of candidates means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of {} candidates solved to finish the interrupted evaluations\n", m_ResumedSolves,
                                m_ResumedCandidates);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    // Report the outcome
    fprintf(pFile, "Algorithm successfully converged on a solution, however more runs may be needed\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
DiscreteDDS_Program()

Optimize the model using Discrete DDS.
**************************************************************************************************************************************************************/
void DiscreteDDS_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        // Create the Discrete DDS algorithm
        DiscreteDDSAlgorithm* DDDS = new DiscreteDDSAlgorithm();

        // Begin the primary worker operations. This transfers information to the secondary workers
        // and manages the solution process
        DDDS->Optimize();

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine
        // Create and setup the secondary worker, telling it to configure from MPI
        ModelWorker worker = ModelWorker(true);

        // Start the work in the processor
        worker.WorkMPI();

        // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
    }
} /* end DiscreteDDS_Program() */
