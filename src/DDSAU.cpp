/**************************************************************************************************************************************************************

DDS for Approximation of Uncertainty (DDS-AU), as described in Tolson and Shoemaker (2008), Water Resources Research. DDS-AU performs a number of independent,
randomly initialized, short-budget DDS searches and selects a single parameter set from each search to approximate the parameter uncertainty.

The pre-refactor implementation ran each search with a separate DDS (or parallel DDS) algorithm object. The Algorithm base class configures and terminates the
MPI workers once per analysis, so this version performs the DDS searches within a single algorithm. When ParallelSearches is enabled, the searches are
advanced together, with one candidate from every active search solved concurrently at each step. Otherwise, the searches are performed one after another.

Original implementation by L. Shawn Matott, based on the DDS-AU method of Bryan Tolson.

**************************************************************************************************************************************************************/

// Include the class header
#include "DDSAU.h"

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

The analysis is a single step, so there is one checkpoint file, OstDdsauAnalysis_0.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that restored searches are identical to the searches that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();   // Objective of an alternative that has not been solved
constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr int kAnalysis = 0;                                              // Number of the only step
constexpr std::string_view kCheckpointStem = "OstDdsauAnalysis_";         // Stem of the checkpoint file name
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file name
constexpr std::string_view kCheckpointHeader = "OstrichDdsauCheckpoint"; // First keyword of the checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of an analysis.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int analysis) {
    return NumberedFilePath(kCheckpointStem, analysis, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(DdsauCheckpointStatus status) {
    switch (status) {
        case DdsauCheckpointStatus::Pending: return "pending";
        case DdsauCheckpointStatus::Evaluated: return "evaluated";
        case DdsauCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file. The section starts on a new line, in case an interrupted update left a partial line at the end of the file. A
checkpoint is not required to continue the analysis, so a failure is logged and the analysis carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before any model is solved
    std::ofstream file(CheckpointPath(kAnalysis), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the DDSAU checkpoint {}", CheckpointPath(kAnalysis).string()).c_str());
        return false;
    }
    return true;
}

/**************************************************************************************************************************************************************
InitialSampleCount()

Returns the number of random initialization samples of a search with the given budget, as in the DDS algorithm.
**************************************************************************************************************************************************************/
int InitialSampleCount(int budget) {
    // A single sample is used if the initialization would take the entire budget
    const int samples = std::max(5, static_cast<int>(0.005 * budget));
    return (samples >= budget) ? 1 : samples;
}

} // namespace

/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. All parameters are assigned default values and then the user input file is checked for overriding values within the
Begin_DDSAU_Alg group.
**************************************************************************************************************************************************************/
DDSAU::DDSAU() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    char yesno[DEF_STR_SZ];
    const char* beginToken = "Begin_DDSAU_Alg";
    const char* endToken = "End_DDSAU_Alg";
    IroncladString inputFilename = GetInFileName();

    // Read DDS-AU information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile == NULL) {
        FileOpenFailure("DDSAU::CTOR", inputFilename);
    }

    // Identify the DDS-AU block within the file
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
            else if (strstr(line, "NumSearches") != NULL) {
                // Set the number of independent searches
                sscanf(line, "%s %d", tmp, &m_nsols);
            }
            else if (strstr(line, "Threshold") != NULL) {
                // Set the behavioral threshold
                sscanf(line, "%s %lf", tmp, &m_fmax);
            }
            else if (strstr(line, "MinItersPerSearch") != NULL) {
                // Set the minimum budget of each search
                sscanf(line, "%s %d", tmp, &m_MinIter);
            }
            else if (strstr(line, "MaxItersPerSearch") != NULL) {
                // Set the maximum budget of each search
                sscanf(line, "%s %d", tmp, &m_MaxIter);
            }
            else if (strstr(line, "ParallelSearches") != NULL) {
                // Advance the searches together
                sscanf(line, "%s %s", tmp, yesno);
                MyStrLwr(yesno);
                m_bParallel = (strcmp(yesno, "yes") == 0);
            }
            else if (strstr(line, "Randomize") != NULL) {
                // Randomly select a behavioral solution from each search
                sscanf(line, "%s %s", tmp, yesno);
                MyStrLwr(yesno);
                m_bRandomize = (strcmp(yesno, "yes") == 0);
            }
            else if (strstr(line, "ReviseAU") != NULL) {
                // Re-use the results of previously completed searches
                sscanf(line, "%s %s", tmp, yesno);
                MyStrLwr(yesno);
                m_bReviseAU = (strcmp(yesno, "yes") == 0);
            }

            // Get the next line
            line = GetNxtDataLine(pFile, inputFilename);
        }
    }
    else {
        // The DDS-AU algorithm has been specified but there is no input block. Log an error.
        LogError(ERR_FILE_IO, "Using default DDSAU algorithm setup.");
    }

    fclose(pFile);

    // Validate the configuration
    if ((m_r_val < 0) || (m_r_val > 1)) {
        LogError(ERR_FILE_IO, "Bad Perturbation value specified for DDSAU Algorithm");
        ExitProgram(1);
    }
    if (m_nsols < 1) {
        LogError(ERR_FILE_IO, "Number of DDSAU searches must be >0");
        ExitProgram(1);
    }
    if (m_MaxIter < 1) {
        LogError(ERR_FILE_IO, "Maximum DDSAU Algorithm iterations must be >0");
        ExitProgram(1);
    }
    if (m_MinIter < 1) {
        LogError(ERR_FILE_IO, "Minimum DDSAU Algorithm iterations must be >0");
        ExitProgram(1);
    }
    if (m_MaxIter < m_MinIter) {
        int itmp = m_MaxIter;
        m_MaxIter = m_MinIter;
        m_MinIter = itmp;
    }

    // TODO: port support for the TelescopingStrategy option. Telescoping corrections are applied to each DDS candidate by the pre-refactor algorithm,
    // but telescoping has not yet been re-enabled within the Algorithm base class.

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the algorithm and it's member variables
**************************************************************************************************************************************************************/
void DDSAU::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets a parameter set into the parameter group so that it is reflected in the log/model state.
**************************************************************************************************************************************************************/
void DDSAU::SetParameterGroup(std::vector<double> parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
CorrectParameters()

Applies any user-specified parameter corrections (expert judgement) to a parameter set and returns the corrected values.
**************************************************************************************************************************************************************/
std::vector<double> DDSAU::CorrectParameters(std::vector<double> parameters) {

    SetParameterGroup(parameters);
    PerformParameterCorrections();

    std::vector<double> corrected;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        corrected.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetEstimatedValueTransformed());
    }

    return corrected;
}

/**************************************************************************************************************************************************************
Evaluate()

Solves a set of parameter sets and returns their objectives. The best solution of the analysis is updated so that the base class can preserve the best model.
**************************************************************************************************************************************************************/
std::vector<double> DDSAU::Evaluate(std::vector<std::vector<double>> samples) {

    std::vector<double> objectives(samples.size(), INFINITY);
    ManageSingleObjectiveIterations(samples, 0, m_pParamGroup->GetNumParams(), objectives);
    m_CurIter += (int)samples.size();

    for (int entrySample = 0; entrySample < (int)samples.size(); entrySample++) {
        if (objectives[entrySample] < m_BestObjective) {
            m_BestObjective = objectives[entrySample];
            m_BestAlternative = samples[entrySample];
        }
    }

    return objectives;
}

/**************************************************************************************************************************************************************
PerturbParam()

Generates a neighboring decision variable value for a single decision variable, following the DDS algorithm. Real-valued parameters are perturbed using a
normal distribution with a standard deviation of r times the parameter range. Integer parameters are perturbed using a uniform distribution and are
guaranteed to change by at least one unit. The new value respects the parameter bounds, using reflection at the bounds.
**************************************************************************************************************************************************************/
double DDSAU::PerturbParam(double x_best, ParameterABC* pParam) {

    double x_new, r;
    double x_max = pParam->GetUpperBoundTransformed();
    double x_min = pParam->GetLowerBoundTransformed();

    if (strcmp(pParam->GetType(), "integer") == 0) {
        r = 2.00 * UniformRandom() - 1.00; // -1 < r < +1
        x_new = x_best + r * m_r_val * (x_max - x_min);

        // Check that a discrete change has been made
        if ((int)x_new == (int)x_best) {
            if (x_new < x_best) x_new = x_new - 1.00; // decrement
            else x_new = x_new + 1.00;                // increment
        }

        // Bounds check
        if ((int)x_new > (int)x_max) x_new = x_best - 1.00;
        if ((int)x_new < (int)x_min) x_new = x_best + 1.00;
    }
    else {
        // Real-valued (and all other) parameters
        x_new = x_best + GaussRandom() * m_r_val * (x_max - x_min);
    }

    // If the new value is outside of the bounds, reflect it back inside
    if (x_new < x_min) {
        x_new = x_min + (x_min - x_new);
        if (x_new > x_max) { x_new = x_min; }
    }
    else if (x_new > x_max) {
        x_new = x_max - (x_new - x_max);
        if (x_new < x_min) { x_new = x_max; }
    }

    return x_new;
}

/**************************************************************************************************************************************************************
AddResult()

Adds the result of an evaluation to the search, accepting the alternative as the best solution if it is no worse than the current best.
**************************************************************************************************************************************************************/
void DdsauSearch::AddResult(const std::vector<double>& alternative, double objective) {

    // Keep every evaluation, since any of them can be selected to represent the search
    objectives.push_back(objective);
    parameters.push_back(alternative);
    const int evaluation = static_cast<int>(objectives.size());

    // The first evaluation is always accepted
    if ((evaluation == 1) || (objective <= Fbest)) {
        Fbest = objective;
        bestParams = alternative;
        recordEvals.push_back(evaluation);
    }
}

/**************************************************************************************************************************************************************
ConfigureSearch()

Sets the budget of a search and the number of its random initialization samples. If ReviseAU is enabled and the results of a previous analysis are available,
they are used in place of a new search.
**************************************************************************************************************************************************************/
void DDSAU::ConfigureSearch(int searchIndex) {

    // Determine the budget of the search
    Search& search = m_Searches[searchIndex];
    if (m_MinIter == m_MaxIter) {
        search.budget = m_MaxIter;
    }
    else {
        search.budget = m_MinIter + (MyRand() % ((m_MaxIter - m_MinIter) + 1));
    }
    search.initFunctEvals = InitialSampleCount(search.budget);

    // Re-use the results of a previous search, if requested and available
    if (m_bReviseAU) {
        ReadSearch(searchIndex);
    }
}

/**************************************************************************************************************************************************************
GenerateCandidates()

Generates the next set of candidates to solve together. With ParallelSearches, every unfinished search contributes; otherwise only the first unfinished search
does. A search contributes its random initialization samples when it starts, and one candidate at a time after that. No candidates are generated once every
search has finished.
**************************************************************************************************************************************************************/
void DDSAU::GenerateCandidates(void) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();
    m_Candidates.clear();
    m_Owners.clear();

    for (int entrySearch = 0; entrySearch < m_nsols; entrySearch++) {
        // Skip searches that have used their budget
        const Search& search = m_Searches[entrySearch];
        if (search.IsFinished()) {
            continue;
        }

        if (search.objectives.empty()) {
            // The search has not started, so create its random initialization samples
            for (int entrySample = 0; entrySample < search.initFunctEvals; entrySample++) {
                std::vector<double> sample;
                for (int k = 0; k < numberOfParameters; k++) {
                    // Place the parameter at a uniformly random point within its range
                    ParameterABC* pParam = m_pParamGroup->GetParamPtr(k);
                    const double range = pParam->GetUpperBoundTransformed() - pParam->GetLowerBoundTransformed();
                    sample.push_back(UniformRandom() * range + pParam->GetLowerBoundTransformed());
                }
                m_Candidates.push_back(CorrectParameters(sample));
                m_Owners.push_back(entrySearch);
            }
        }
        else {
            // Perturb the best solution of the search
            m_Candidates.push_back(GenerateCandidate(search));
            m_Owners.push_back(entrySearch);
        }

        // Without parallel searches, each search is finished before the next one starts
        if (!m_bParallel) {
            break;
        }
    }
}

/**************************************************************************************************************************************************************
GenerateCandidate()

Generates a candidate for a search by perturbing a randomly selected subset of the parameters of its best solution, following the DDS algorithm. The
probability that a parameter is selected decreases as the budget of the search is used.
**************************************************************************************************************************************************************/
std::vector<double> DDSAU::GenerateCandidate(const Search& search) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Determine the probability that a decision variable is selected as a neighbor. The initialization is not part of the perturbation budget.
    const int iteration = static_cast<int>(search.objectives.size()) - search.initFunctEvals + 1;
    const int itersRemaining = search.budget - search.initFunctEvals;
    const double Pn = (itersRemaining > 1) ? (1.0 - log(double(iteration)) / log(double(itersRemaining))) : 0.00;

    // Define the candidate initially as the current best solution
    std::vector<double> candidate = search.bestParams;

    // Randomly select decision variables in the neighborhood to perturb
    int dvnCount = 0;
    for (int k = 0; k < numberOfParameters; k++) {
        if (UniformRandom() < Pn) {
            dvnCount++;
            candidate[k] = PerturbParam(search.bestParams[k], m_pParamGroup->GetParamPtr(k));
        }
    }

    // If no decision variables were selected at random, select one. The index is clamped because the random number can be exactly zero.
    if (dvnCount == 0) {
        int dv = (int)(ceil((double)(numberOfParameters) * UniformRandom())) - 1;
        dv = std::clamp(dv, 0, numberOfParameters - 1);
        candidate[dv] = PerturbParam(search.bestParams[dv], m_pParamGroup->GetParamPtr(dv));
    }

    // Return the candidate as it will be solved
    return CorrectParameters(candidate);
}

/**************************************************************************************************************************************************************
EvaluateCandidates()

Checkpoints the candidates, solves them together, and adds each result to its search. The results are processed search by search, so each search is unaffected
by the others.
**************************************************************************************************************************************************************/
void DDSAU::EvaluateCandidates(void) {

    // Checkpoint the candidates, so that they can be solved again if the analysis is interrupted
    WriteCheckpointCandidates();

    // Solve every candidate, then add the results to their searches
    const std::vector<double> objectives = Evaluate(m_Candidates);
    for (std::size_t entryCandidate = 0; entryCandidate < m_Candidates.size(); entryCandidate++) {
        m_Searches[m_Owners[entryCandidate]].AddResult(m_Candidates[entryCandidate], objectives[entryCandidate]);
    }

    // Checkpoint the results, which marks the candidates as finished
    WriteCheckpointResults(objectives);
    m_Candidates.clear();
    m_Owners.clear();
}

/**************************************************************************************************************************************************************
SelectSolution()

Selects the evaluation that represents a search. The best solution of the search is used unless Randomize is enabled and the search found at least one
behavioral solution, in which case one of the behavioral solutions is selected at random.
**************************************************************************************************************************************************************/
void DDSAU::SelectSolution(Search& search) {

    // Count the behavioral solutions and identify the best solution
    int nBehavioral = 0;
    int bestIndex = 0;
    for (int entry = 0; entry < (int)search.objectives.size(); entry++) {
        if (search.objectives[entry] <= m_fmax) { nBehavioral++; }
        if (search.objectives[entry] < search.objectives[bestIndex]) { bestIndex = entry; }
    }

    if ((m_bRandomize == false) || (nBehavioral == 0)) {
        // Use the best solution
        search.selected = bestIndex;
    }
    else {
        // Randomly select a behavioral solution
        int whichBehavioral = 1 + (MyRand() % nBehavioral);
        int count = 0;
        for (int entry = 0; entry < (int)search.objectives.size(); entry++) {
            if (search.objectives[entry] <= m_fmax) { count++; }
            if (count == whichBehavioral) {
                search.selected = entry;
                break;
            }
        }
    }
}

/**************************************************************************************************************************************************************
ReadSearch()

Reads the evaluations of a previously completed search from the OstModel0_DDS[M].txt file. Returns false if the file is missing or contains no evaluations,
in which case the search is performed again.
**************************************************************************************************************************************************************/
bool DDSAU::ReadSearch(int searchIndex) {

    char fileName[DEF_STR_SZ];
    sprintf(fileName, "OstModel0_DDS%d.txt", searchIndex);
    FILE* pFile = fopen(fileName, "r");
    if (pFile == NULL) {
        return false;
    }

    int numberOfParameters = m_pParamGroup->GetNumParams();
    Search search;
    char line[DEF_STR_SZ * 4];

    // Skip the header and read each evaluation
    bool bHeader = true;
    while (fgets(line, sizeof(line), pFile) != NULL) {
        if (bHeader) { bHeader = false; continue; }

        std::vector<double> values;
        char* pTok = strtok(line, " \t\r\n");
        while (pTok != NULL) {
            values.push_back(atof(pTok));
            pTok = strtok(NULL, " \t\r\n");
        }
        if ((int)values.size() < numberOfParameters + 2) {
            continue;
        }

        // Convert the parameters into the transformed space used by the search
        std::vector<double> parameters;
        for (int k = 0; k < numberOfParameters; k++) {
            parameters.push_back(m_pParamGroup->GetParamPtr(k)->ConvertInVal(values[k + 2]));
        }

        // Add the evaluation to the search
        search.AddResult(parameters, values[1]);
    }
    fclose(pFile);

    if (search.objectives.empty()) {
        return false;
    }

    printf("Using previous results located in %s\n", fileName);
    search.budget = (int)search.objectives.size();
    search.bRevised = true;
    m_Searches[searchIndex] = search;

    // Track the best solution of the analysis
    for (int entry = 0; entry < (int)search.objectives.size(); entry++) {
        if (search.objectives[entry] < m_BestObjective) {
            m_BestObjective = search.objectives[entry];
            m_BestAlternative = search.parameters[entry];
        }
    }

    return true;
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if the checkpoint file of a DDSAU analysis is in the working directory.
**************************************************************************************************************************************************************/
bool DDSAU::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the name of the checkpoint file, OstDdsauAnalysis_0.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string DDSAU::CheckpointFilePattern(void) {
    return std::format("{}{}{}", kCheckpointStem, kAnalysis, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Writes the settings of the analysis, the parameters with their bounds, and the budget of each search. This is written once when the analysis starts, which
creates the file, and once each time the analysis is resumed. The evaluations of a search are not repeated, since they are rebuilt from the results sections.
The section ends with EndPending; a section without it is ignored.
**************************************************************************************************************************************************************/
void DDSAU::WriteCheckpointPending(void) {

    // A new file starts by identifying the file format and the step
    std::string text;
    if (!CheckpointsExist()) {
        text += std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
        text += std::format("Analysis {}\n", kAnalysis);
    }
    text += "BeginPending\n";

    // Settings of the analysis, using the same keywords as the input file
    text += std::format("PerturbationValue {}\n", m_r_val);
    text += std::format("NumSearches {}\n", m_nsols);
    text += std::format("MinItersPerSearch {}\n", m_MinIter);
    text += std::format("MaxItersPerSearch {}\n", m_MaxIter);
    text += std::format("ParallelSearches {}\n", m_bParallel ? "yes" : "no");
    text += std::format("Threshold {}\n", m_fmax);
    text += std::format("Randomize {}\n", m_bRandomize ? "yes" : "no");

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

    // Write each search: its index, budget, initialization samples, if it was re-used by ReviseAU, and the evaluations held in this file. The results of a
    // re-used search stay in its OstModel0_DDS file.
    text += std::format("Evaluations {}\n", m_CurIter);
    for (int entrySearch = 0; entrySearch < m_nsols; entrySearch++) {
        const Search& search = m_Searches[entrySearch];
        text += std::format("Search {} {} {} {} {}\n", entrySearch, search.budget, search.initFunctEvals, search.bRevised ? 1 : 0,
                            search.bRevised ? 0 : search.objectives.size());
    }
    text += "EndPending\n";
    AppendToCheckpoint(text);

    // The analysis is under way, so it is no longer marked as finished
    m_bCheckpointEvaluated = false;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointCandidates()

Appends the candidates that are about to be solved. The section is numbered with the evaluation of its first candidate, counted over all searches.
**************************************************************************************************************************************************************/
void DDSAU::WriteCheckpointCandidates(void) {

    // Write each candidate on its own line: its index in the set, the search it belongs to, then its values
    std::string text = std::format("BeginCandidates {}\n", m_CurIter + 1);
    for (std::size_t entryCandidate = 0; entryCandidate < m_Candidates.size(); entryCandidate++) {
        text += std::format("Candidate {} {} {}\n", entryCandidate, m_Owners[entryCandidate], FormatRoundTrip(m_Candidates[entryCandidate]));
    }

    // Close the section, which marks the candidates as usable
    text += "EndCandidates\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the objectives of the candidates, once they have been solved.
**************************************************************************************************************************************************************/
void DDSAU::WriteCheckpointResults(const std::vector<double>& objectives) {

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

Appends the solution selected from each search, once every search has finished and been recorded. The selections are kept because they can be random.
**************************************************************************************************************************************************************/
void DDSAU::WriteCheckpointEvaluated(void) {

    // Write the index of the evaluation selected from each search
    std::string text = "BeginEvaluated\n";
    for (int entrySearch = 0; entrySearch < m_nsols; entrySearch++) {
        text += std::format("Selected {} {}\n", entrySearch, m_Searches[entrySearch].selected);
    }
    text += "EndEvaluated\n";

    // Remember that the result is in the file
    m_bCheckpointEvaluated = AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker, once the analysis has ended.
**************************************************************************************************************************************************************/
void DDSAU::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint("Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each reading function reads one line of the checkpoint file, given the values that follow its keyword, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, DdsauCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Settings that are either yes or no
    if (key == "ParallelSearches" || key == "Randomize") {
        if (values.empty() || (values[0] != "yes" && values[0] != "no")) { return false; }
        (key == "Randomize" ? checkpoint.randomize : checkpoint.parallel) = (values[0] == "yes");
        return true;
    }

    // All other lines hold numbers
    const std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers || numbers->empty()) { return false; }
    const double value = numbers->front();

    // Bounds, with one value per parameter
    if (key == "LowerBounds") { checkpoint.lowerBounds = *numbers; }
    else if (key == "UpperBounds") { checkpoint.upperBounds = *numbers; }

    // Settings of the analysis
    else if (key == "PerturbationValue") { checkpoint.perturbation = value; }
    else if (key == "NumSearches") { checkpoint.numSearches = static_cast<int>(value); }
    else if (key == "MinItersPerSearch") { checkpoint.minIterations = static_cast<int>(value); }
    else if (key == "MaxItersPerSearch") { checkpoint.maxIterations = static_cast<int>(value); }
    else if (key == "Threshold") { checkpoint.threshold = value; }
    else if (key == "Evaluations") { checkpoint.evaluations = static_cast<int>(value); }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
ReadSearchLine()

Reads a line of the form "Search <index> <budget> <initialization samples> <revised> <evaluations>". The searches are written in order, so each index must
follow the one before it. The evaluation count is returned separately, since it is only used to check the replay.
**************************************************************************************************************************************************************/
bool ReadSearchLine(std::span<const std::string> values, std::vector<DdsauSearch>& searches, std::vector<int>& evaluationCounts) {

    // Every value must be an integer
    std::vector<int> numbers;
    for (const std::string& value : values) {
        const std::optional<int> number = ParseInt(value);
        if (!number) { return false; }
        numbers.push_back(*number);
    }
    if (numbers.size() != 5 || numbers[0] != std::ssize(searches) || numbers[1] < 1) { return false; }

    // Add the search
    DdsauSearch search;
    search.budget = numbers[1];
    search.initFunctEvals = numbers[2];
    search.bRevised = (numbers[3] != 0);
    searches.push_back(search);
    evaluationCounts.push_back(numbers[4]);
    return true;
}

/**************************************************************************************************************************************************************
ResetSelection()

Clears the solution selected from a search, so that it is selected again. The earlier selection is remembered because it is already in OstOutput0.txt.
**************************************************************************************************************************************************************/
void ResetSelection(DdsauSearch& search) {
    if (search.selected >= 0) { search.recordedSelection = search.selected; }
    search.selected = -1;
}

/**************************************************************************************************************************************************************
RestrictToBounds()

Applies new parameter bounds to a search. If the best solution is outside the bounds, the search is started again with the same budget, since its candidates
were generated from that solution. Otherwise, any evaluation outside the bounds is given an infinite objective so that it cannot be selected. Returns true if
the search was started again.

This is used both when resuming and when replaying the checkpoint file, so that a second warm start rebuilds the same searches.
**************************************************************************************************************************************************************/
bool RestrictToBounds(DdsauSearch& search, const std::vector<double>& lowerBounds, const std::vector<double>& upperBounds) {

    // Returns true if every value of an alternative is within the bounds
    const auto isInside = [&](const std::vector<double>& alternative) {
        for (std::size_t entryParameter = 0; entryParameter < alternative.size(); entryParameter++) {
            if (alternative[entryParameter] < lowerBounds[entryParameter] || alternative[entryParameter] > upperBounds[entryParameter]) { return false; }
        }
        return true;
    };

    // Start the search again if its best solution is outside the bounds
    if (!search.objectives.empty() && !isInside(search.bestParams)) {
        DdsauSearch restarted;
        restarted.budget = search.budget;
        restarted.initFunctEvals = InitialSampleCount(search.budget);
        restarted.bRestarted = true;
        search = restarted;
        return true;
    }

    // Exclude the evaluations outside the bounds
    for (std::size_t entry = 0; entry < search.objectives.size(); entry++) {
        if (!isInside(search.parameters[entry])) {
            search.objectives[entry] = kInfinity;
            if (search.selected == static_cast<int>(entry)) { ResetSelection(search); }
        }
    }
    return false;
}

/**************************************************************************************************************************************************************
ApplyPendingSection()

Replaces the settings and searches of the checkpoint with those of a new pending section, keeping the evaluations made before it. Changes to the bounds and to
the selection settings are applied to those evaluations, as they were when the section was written. Returns false if the result does not match the evaluation
counts in the section.
**************************************************************************************************************************************************************/
bool ApplyPendingSection(DdsauCheckpoint& checkpoint, DdsauCheckpoint pending, const std::vector<int>& evaluationCounts) {

    // Differences from the previous pending section, if there is one
    const bool boundsChanged = pending.lowerBounds != checkpoint.lowerBounds || pending.upperBounds != checkpoint.upperBounds;
    const bool selectionChanged = pending.threshold != checkpoint.threshold || pending.randomize != checkpoint.randomize;

    // The searches must be complete before their evaluations are carried over
    if (std::ssize(pending.searches) != pending.numSearches) { return false; }
    for (std::size_t entrySearch = 0; entrySearch < pending.searches.size(); entrySearch++) {
        DdsauSearch& search = pending.searches[entrySearch];
        if (entrySearch < checkpoint.searches.size()) {
            // Carry over the evaluations, using the budget from the new section
            DdsauSearch previous = std::move(checkpoint.searches[entrySearch]);
            previous.budget = search.budget;
            previous.initFunctEvals = search.initFunctEvals;
            previous.bRevised = search.bRevised;

            // Apply the changes in the same order as RestoreCheckpoint()
            if (boundsChanged) { RestrictToBounds(previous, pending.lowerBounds, pending.upperBounds); }
            if (selectionChanged) { ResetSelection(previous); }
            search = std::move(previous);
        }
        else {
            // The search was added by a warm start. In the first pending section every search is new, and this has no effect.
            search.bRestarted = !checkpoint.searches.empty();
        }

        // The replayed evaluations must agree with the count that was written
        if (std::ssize(search.objectives) != evaluationCounts[entrySearch]) { return false; }
    }

    // The new section replaces the earlier state, including any candidates that were waiting
    checkpoint = std::move(pending);
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads a checkpoint file and rebuilds the searches by replaying its sections in order. Returns nothing if the file is not a checkpoint of this version, has no
complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored.
**************************************************************************************************************************************************************/
std::optional<DdsauCheckpoint> DDSAU::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file
    enum class Section { None, Pending, Candidates, Results, Evaluated };

    // The checkpoint being rebuilt, and the values of the section being read. The values are discarded if the section is never closed.
    DdsauCheckpoint checkpoint;                                         // State after the last complete section
    DdsauCheckpoint pending;                                            // Pending section being read
    std::vector<int> evaluationCounts;                                  // Evaluations of each search of the pending section
    std::vector<std::vector<double>> candidates;                        // Candidates being read
    std::vector<int> owners;                                            // Search of each candidate being read
    std::vector<double> objectives;                                     // Objectives being read
    std::vector<int> selections;                                        // Selected solutions being read

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    int version = 0;                                                    // Version of the file format
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed
    std::optional<int> firstEvaluation;                                 // Evaluation number of the current candidates or results section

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
            pending = DdsauCheckpoint{};
            evaluationCounts.clear();
            valid = true;
        } else if (key == "BeginCandidates" || key == "BeginResults") {
            section = (key == "BeginCandidates") ? Section::Candidates : Section::Results;
            firstEvaluation = values.empty() ? std::nullopt : ParseInt(values[0]);
            candidates.clear();
            owners.clear();
            objectives.clear();
            valid = true;
        } else if (key == "BeginEvaluated") {
            section = Section::Evaluated;
            selections.clear();
            valid = true;

        // End of the pending section, which updates the settings and searches
        } else if (key == "EndPending" && section == Section::Pending) {
            if (!valid || pending.parameterNames.empty() || pending.lowerBounds.size() != pending.parameterNames.size() ||
                pending.upperBounds.size() != pending.parameterNames.size()) {
                return std::nullopt;
            }
            if (!ApplyPendingSection(checkpoint, std::move(pending), evaluationCounts)) { return std::nullopt; }
            started = true;
            section = Section::None;

        // End of the candidates, which are now waiting for their results
        } else if (key == "EndCandidates" && section == Section::Candidates) {
            if (!started || !valid || firstEvaluation != checkpoint.evaluations + 1) { return std::nullopt; }
            checkpoint.candidates = candidates;
            checkpoint.owners = owners;
            section = Section::None;

        // End of the results. There must be one objective for every waiting candidate.
        } else if (key == "EndResults" && section == Section::Results) {
            if (!valid || firstEvaluation != checkpoint.evaluations + 1 || objectives.size() != checkpoint.candidates.size()) { return std::nullopt; }

            // Replay the results into their searches
            for (std::size_t entryCandidate = 0; entryCandidate < objectives.size(); entryCandidate++) {
                checkpoint.searches[checkpoint.owners[entryCandidate]].AddResult(checkpoint.candidates[entryCandidate], objectives[entryCandidate]);
            }
            checkpoint.evaluations += static_cast<int>(objectives.size());

            // The candidates are finished
            checkpoint.candidates.clear();
            checkpoint.owners.clear();
            section = Section::None;

        // End of the analysis, with one selected solution for every search
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            if (!valid || selections.size() != checkpoint.searches.size()) { return std::nullopt; }
            for (std::size_t entrySearch = 0; entrySearch < selections.size(); entrySearch++) {
                checkpoint.searches[entrySearch].selected = selections[entrySearch];
                checkpoint.searches[entrySearch].bRestarted = false;    // The new selection has been recorded
            }
            checkpoint.status = DdsauCheckpointStatus::Evaluated;
            section = Section::None;

        // Completion marker, which only counts after the selected solutions
        } else if (key == "Complete" && section == Section::None) {
            if (checkpoint.status == DdsauCheckpointStatus::Evaluated) { checkpoint.status = DdsauCheckpointStatus::Complete; }

        // Values of the pending section
        } else if (section == Section::Pending) {
            valid = valid && ((key == "Search") ? ReadSearchLine(values, pending.searches, evaluationCounts) : ReadPendingValue(key, values, pending));

        // Values of the candidates section: the index, the search, then one value per parameter
        } else if (section == Section::Candidates) {
            const bool indexed = key == "Candidate" && values.size() == checkpoint.parameterNames.size() + 2 &&
                                 ParseInt(values[0]) == static_cast<int>(candidates.size());
            const std::optional<int> owner = indexed ? ParseInt(values[1]) : std::nullopt;
            std::optional<std::vector<double>> candidate = indexed ? ParseDoubles(values.subspan(2)) : std::nullopt;

            // The search must exist
            valid = valid && candidate && owner && *owner >= 0 && *owner < std::ssize(checkpoint.searches);
            if (valid) {
                candidates.push_back(std::move(*candidate));
                owners.push_back(*owner);
            }

        // Values of the results section: the index of the candidate, then its objective
        } else if (section == Section::Results) {
            const bool indexed = key == "Objective" && values.size() == 2 && ParseInt(values[0]) == static_cast<int>(objectives.size());
            const std::optional<double> objective = indexed ? ParseDouble(values[1]) : std::nullopt;
            valid = valid && objective.has_value();
            if (valid) { objectives.push_back(*objective); }

        // Values of the evaluated section: the index of the search, then the evaluation selected from it
        } else if (section == Section::Evaluated) {
            const bool indexed = key == "Selected" && values.size() == 2 && ParseInt(values[0]) == static_cast<int>(selections.size());
            const std::optional<int> selected = indexed ? ParseInt(values[1]) : std::nullopt;
            valid = valid && selected && *selected >= 0;
            if (valid) { selections.push_back(*selected); }
        }

        // Any other line was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (version != kCheckpointVersion || !started) { return std::nullopt; }

    // Return the checkpoint to the calling function
    checkpoint.file = path;
    checkpoint.version = version;
    return checkpoint;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new analysis. The output files are started, the results of previous searches are deleted unless they are being revised, and the budget of each search
is set and checkpointed. The searches are performed by Optimize().
**************************************************************************************************************************************************************/
void DDSAU::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("DDSAU", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Delete the results of previous searches, unless they are being revised
    if (!m_bReviseAU) {
        int numberOfMpiProcesses;
        MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
        for (int proc = 0; proc < numberOfMpiProcesses; proc++) {
            for (int entrySearch = 0; entrySearch < m_nsols; entrySearch++) {
                // Files that do not exist are ignored
                remove(std::format("OstModel{}_DDS{}.txt", proc, entrySearch).c_str());
                remove(std::format("OstOutput{}_DDS{}.txt", proc, entrySearch).c_str());
            }
        }
    }

    // Configure each search
    m_Searches = std::vector<Search>(m_nsols);
    for (int entrySearch = 0; entrySearch < m_nsols; entrySearch++) {
        ConfigureSearch(entrySearch);
    }

    // Checkpoint the start of the analysis
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the searches from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- Algorithm settings take their values from the current input file. The budgets of existing searches do not change, so MinItersPerSearch and MaxItersPerSearch
  only apply to added searches.
- If NumSearches was raised, searches are added. If it was lowered, the last searches are dropped.
- If Threshold or Randomize changed, the solutions are selected again from the finished searches.
- If the parameter bounds changed, a search whose best solution is outside the new bounds is started again. Other evaluations outside the bounds are excluded.
- Searches re-used by ReviseAU are read from their OstModel0_DDS files again, and are performed if the file is missing.
Nothing is written to the checkpoint if there is nothing left to do.
**************************************************************************************************************************************************************/
void DDSAU::RestoreCheckpoint(DdsauCheckpoint checkpoint) {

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
    // The parameters must be the same, in the same order, for the evaluations to have the same meaning
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (checkpoint.perturbation != m_r_val) {
        note(std::format("PerturbationValue changed from {} to {}", checkpoint.perturbation, m_r_val));
    }
    if (checkpoint.parallel != m_bParallel) {
        note(std::format("ParallelSearches changed from {} to {}", checkpoint.parallel ? "yes" : "no", m_bParallel ? "yes" : "no"));
    }

    // Budgets, which are only used when a search is added
    if (checkpoint.minIterations != m_MinIter || checkpoint.maxIterations != m_MaxIter) {
        note(std::format("Evaluations per search changed from {} to {} into {} to {}; this only applies to added searches", checkpoint.minIterations,
                         checkpoint.maxIterations, m_MinIter, m_MaxIter));
    }

    // Selection settings
    const bool selectionChanged = checkpoint.threshold != m_fmax || checkpoint.randomize != m_bRandomize;
    if (checkpoint.threshold != m_fmax) {
        note(std::format("Threshold changed from {} to {}", checkpoint.threshold, m_fmax));
    }
    if (checkpoint.randomize != m_bRandomize) {
        note(std::format("Randomize changed from {} to {}", checkpoint.randomize ? "yes" : "no", m_bRandomize ? "yes" : "no"));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Searches
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_CurIter = checkpoint.evaluations;
    m_Searches = std::move(checkpoint.searches);

    // Drop searches that are no longer wanted, before any of their files are read
    const int savedSearches = static_cast<int>(m_Searches.size());
    if (m_nsols < savedSearches) {
        m_Searches.resize(m_nsols);
        note(std::format("NumSearches changed from {} to {}; {} searches were dropped", savedSearches, m_nsols, savedSearches - m_nsols));
    }

    // Read the results of the searches that were re-used by ReviseAU, which are not in the checkpoint
    for (int entrySearch = 0; entrySearch < static_cast<int>(m_Searches.size()); entrySearch++) {
        if (!m_Searches[entrySearch].bRevised) {
            continue;
        }

        // Reading replaces the search, so keep how its solution was selected
        const Search saved = m_Searches[entrySearch];
        if (ReadSearch(entrySearch)) {
            m_Searches[entrySearch].selected = (saved.selected < std::ssize(m_Searches[entrySearch].objectives)) ? saved.selected : -1;
            m_Searches[entrySearch].recordedSelection = saved.recordedSelection;
        }
        else {
            // The results are gone, so perform the search
            m_Searches[entrySearch] = Search{};
            m_Searches[entrySearch].budget = saved.budget;
            m_Searches[entrySearch].initFunctEvals = InitialSampleCount(saved.budget);
            m_Searches[entrySearch].bRestarted = true;
            note(std::format("The results of revised search {} were not found; the search will be performed", entrySearch));
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    std::vector<double> lowerBounds;                                    // Current lower bounds (transformed)
    std::vector<double> upperBounds;                                    // Current upper bounds (transformed)
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        // Get the current bounds of the parameter
        lowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        upperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());

        // Report each parameter whose bounds changed
        if (lowerBounds.back() != checkpoint.lowerBounds[entryParameter] || upperBounds.back() != checkpoint.upperBounds[entryParameter]) {
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.parameterNames[entryParameter],
                             checkpoint.lowerBounds[entryParameter], checkpoint.upperBounds[entryParameter], lowerBounds.back(), upperBounds.back()));
        }
    }

    // Apply changed bounds to every search. The interrupted candidates are dropped, and are generated again within the new bounds.
    const bool boundsChanged = lowerBounds != checkpoint.lowerBounds || upperBounds != checkpoint.upperBounds;
    if (boundsChanged) {
        int restarted = 0;                                              // Number of searches started again
        for (Search& search : m_Searches) {
            if (RestrictToBounds(search, lowerBounds, upperBounds)) { restarted++; }
        }
        checkpoint.candidates.clear();
        checkpoint.owners.clear();
        if (restarted > 0) {
            note(std::format("The best solutions of {} searches are outside the new bounds; these searches were started again", restarted));
        }
    }

    // Select the solutions again if the selection settings changed
    if (selectionChanged) {
        for (Search& search : m_Searches) { ResetSelection(search); }
    }

    // Add new searches
    if (m_nsols > savedSearches) {
        m_Searches.resize(m_nsols);
        for (int entrySearch = savedSearches; entrySearch < m_nsols; entrySearch++) {
            ConfigureSearch(entrySearch);
            m_Searches[entrySearch].bRestarted = true;                  // Always record it, even if an earlier search had the same index
        }
        note(std::format("NumSearches changed from {} to {}; {} searches were added", savedSearches, m_nsols, m_nsols - savedSearches));
    }

    // Keep the interrupted candidates of the remaining searches
    for (std::size_t entryCandidate = 0; entryCandidate < checkpoint.candidates.size(); entryCandidate++) {
        if (checkpoint.owners[entryCandidate] < m_nsols) {
            m_Candidates.push_back(std::move(checkpoint.candidates[entryCandidate]));
            m_Owners.push_back(checkpoint.owners[entryCandidate]);
        }
    }

    // Find the best solution of the analysis
    m_BestObjective = kInfinity;
    m_BestAlternative.clear();
    for (const Search& search : m_Searches) {
        for (std::size_t entry = 0; entry < search.objectives.size(); entry++) {
            if (search.objectives[entry] < m_BestObjective) {
                m_BestObjective = search.objectives[entry];
                m_BestAlternative = search.parameters[entry];
            }
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the analysis resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedEvaluation = m_CurIter;
    m_ResumedStatus = checkpoint.status;
    m_ResumedCandidates = static_cast<int>(m_Candidates.size());
    m_bCheckpointEvaluated = (checkpoint.status != DdsauCheckpointStatus::Pending);
    m_bCheckpointComplete = (checkpoint.status == DdsauCheckpointStatus::Complete);

    // Checkpoint the reconciled state, if any search or selection is unfinished or the searches changed
    const bool unfinished = std::ranges::any_of(m_Searches, [](const Search& search) { return !search.IsFinished() || search.selected < 0; });
    if (unfinished || boundsChanged || m_nsols != savedSearches) {
        WriteCheckpointPending();
    }
}

/**************************************************************************************************************************************************************
Optimize()

Approximate the parameter uncertainty using DDS-AU.

The analysis is checkpointed before and after each set of candidates is solved. When warm starting, the previous model solves are loaded into the cache, the
searches are rebuilt from the checkpoint, and candidates that were interrupted are solved before the searches continue. The cache is only checked if caching
is enabled in the input file; otherwise the interrupted candidates are solved again.

The checkpoint file is never deleted. A new analysis (without warm start) stops with an error if a checkpoint file from a previous analysis is present, so that
it is neither overwritten nor mistaken for the checkpoint of the new analysis.
**************************************************************************************************************************************************************/
void DDSAU::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<DdsauCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadCheckpointFile(CheckpointPath(kAnalysis));
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable DDSAU checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("A checkpoint file from a previous DDSAU analysis ({}) was found in {}. To resume that analysis, set OstrichWarmStart to "
                                  "yes. To start a new analysis, including one that uses ReviseAU, move or delete this file first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Restore the previous analysis, or start a new one
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }

    // Finish the candidates that were interrupted
    if (!m_Candidates.empty()) {
        const int solvesBefore = m_NumSolves;
        EvaluateCandidates();

        // Count the solves that were needed, for the ending metrics
        m_ResumedSolves = m_NumSolves - solvesBefore;
    }

    // Perform the searches, one set of candidates at a time, until every search has finished
    for (GenerateCandidates(); !m_Candidates.empty(); GenerateCandidates()) {
        EvaluateCandidates();
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Post-process the searches
    m_nbhvr = 0;
    for (int entrySearch = 0; entrySearch < m_nsols; entrySearch++) {
        RecordSearch(entrySearch);
    }

    // Checkpoint the selected solutions and the end of the analysis, unless a resumed analysis was already finished and nothing changed
    if (!m_bCheckpointEvaluated) {
        WriteCheckpointEvaluated();
    }
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Write the summary and algorithm metrics
    WriteSummary();
    WriteEndingMetrics();
}

/**************************************************************************************************************************************************************
RecordSearch()

Selects the solution that represents a finished search, writes the output files of the search, and records the solution. A resumed analysis keeps the solution
that was already selected, and does not record the same solution twice.
**************************************************************************************************************************************************************/
void DDSAU::RecordSearch(int searchIndex) {

    // Select a solution, unless a resumed analysis already has one
    Search& search = m_Searches[searchIndex];
    const bool isNew = search.selected < 0;
    if (isNew) {
        SelectSolution(search);
    }

    // Count the behavioral solutions
    if (search.objectives[search.selected] <= m_fmax) {
        m_nbhvr++;
    }

    // The files of a revised search are already in place
    if (!search.bRevised) {
        WriteSearch(searchIndex);
    }

    // Decide if the solution is already in the output file
    bool isRecorded = !isNew || (search.selected == search.recordedSelection);
    if (!isRecorded && !m_bRandomize && !search.bRestarted && search.recordedSelection < 0) {
        // The analysis may have stopped after the solution was recorded and before it was checkpointed. Without Randomize the same solution is selected.
        isRecorded = m_bResumed && IsIterationRecorded(searchIndex);
    }

    // Record the solution selected from the search
    if (!isRecorded) {
        SetParameterGroup(search.parameters[search.selected]);
        WriteRecord2(searchIndex, search.objectives[search.selected], (double)search.budget, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }
}

/**************************************************************************************************************************************************************
WriteSolutionLine()

Writes an evaluation number, objective, and parameter set (in the untransformed space) to a file.
**************************************************************************************************************************************************************/
void DDSAU::WriteSolutionLine(FILE* pFile, int run, double objective, std::vector<double> parameters) {

    fprintf(pFile, "%-4d  %E  ", run, objective);
    SetParameterGroup(parameters);
    m_pParamGroup->Write(pFile, WRITE_SCI);
    fprintf(pFile, "\n");
}

/**************************************************************************************************************************************************************
WriteSearch()

Writes the output files of a search. OstModel0_DDS[M].txt lists every evaluation of the search and is read by the ReviseAU option. OstOutput0_DDS[M].txt lists
each improvement to the best solution of the search, followed by a final record.
**************************************************************************************************************************************************************/
void DDSAU::WriteSearch(int searchIndex) {

    Search& search = m_Searches[searchIndex];
    char fileName[DEF_STR_SZ];

    // Write every evaluation of the search
    sprintf(fileName, "OstModel0_DDS%d.txt", searchIndex);
    FILE* pFile = fopen(fileName, "w");
    fprintf(pFile, "Run   obj.function  ");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "\n");
    for (int entry = 0; entry < (int)search.objectives.size(); entry++) {
        WriteSolutionLine(pFile, entry + 1, search.objectives[entry], search.parameters[entry]);
    }
    fclose(pFile);

    // Write the improvements to the best solution of the search
    sprintf(fileName, "OstOutput0_DDS%d.txt", searchIndex);
    pFile = fopen(fileName, "w");
    fprintf(pFile, "DDS Search %d of the DDS-AU analysis\n", searchIndex);
    fprintf(pFile, "Budget                  : %d\n", search.budget);
    fprintf(pFile, "Initialization Samples  : %d\n", search.initFunctEvals);
    fprintf(pFile, "Run   %-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Trials Remaining\n");
    for (int evaluation : search.recordEvals) {
        fprintf(pFile, "%-4d  %E  ", evaluation, search.objectives[evaluation - 1]);
        SetParameterGroup(search.parameters[evaluation - 1]);
        m_pParamGroup->Write(pFile, WRITE_SCI);
        fprintf(pFile, "%E\n", (double)(search.budget - evaluation));
    }
    if (search.recordEvals.empty() || (search.recordEvals.back() != search.budget)) {
        fprintf(pFile, "%-4d  %E  ", search.budget, search.Fbest);
        SetParameterGroup(search.bestParams);
        m_pParamGroup->Write(pFile, WRITE_SCI);
        fprintf(pFile, "%E\n", 0.00);
    }
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteSummary()

Writes the OstOutputDDSAU.txt summary file, which lists the solution selected from each search, the algorithm metrics, and the behavioral solutions.
**************************************************************************************************************************************************************/
void DDSAU::WriteSummary(void) {

    FILE* pFile = fopen("OstOutputDDSAU.txt", "w");
    if (m_bParallel) { fprintf(pFile, "Parallel DDS for Approximation of Uncertainty (PDDSAU)\n"); }
    else { fprintf(pFile, "DDS for Approximation of Uncertainty (DDSAU)\n"); }

    // Write the solution selected from each search
    fprintf(pFile, "Iter  Run   obj.function  ");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "\n");
    for (int i = 0; i < m_nsols; i++) {
        Search& search = m_Searches[i];
        fprintf(pFile, "%-4d  ", i);
        WriteSolutionLine(pFile, search.selected + 1, search.objectives[search.selected], search.parameters[search.selected]);
    }

    // Write the algorithm metrics
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm                : DDS for Approximating Uncertainty (DDSAU)\n");
    fprintf(pFile, "Perturbation Value       : %0.2lf\n", m_r_val);
    fprintf(pFile, "Desired # of Samples     : %d\n", m_nsols);
    fprintf(pFile, "Actual # of Samples      : %d\n", m_nbhvr);
    fprintf(pFile, "Min DDS Evals per Sample : %d\n", m_MinIter);
    fprintf(pFile, "Max DDS Evals per Sample : %d\n", m_MaxIter);
    fprintf(pFile, "Behavioral Threshold     : %E\n", m_fmax);
    fprintf(pFile, "Parallel searches?       : %s\n", m_bParallel ? "yes" : "no");
    fprintf(pFile, "Randomize samples?       : %s\n", m_bRandomize ? "yes" : "no");
    fprintf(pFile, "Revise Previous DDS AU?  : %s\n", m_bReviseAU ? "yes" : "no");
    fprintf(pFile, "Total Evals              : %d\n", m_NumSolves);

    // Write the behavioral solutions
    fprintf(pFile, "\nList of Behavioral Solutions\n");
    fprintf(pFile, "Iter  Run   obj.function  ");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "\n");
    for (int i = 0; i < m_nsols; i++) {
        Search& search = m_Searches[i];
        if (search.objectives[search.selected] <= m_fmax) {
            fprintf(pFile, "%-4d  ", i);
            WriteSolutionLine(pFile, search.selected + 1, search.objectives[search.selected], search.parameters[search.selected]);
        }
    }

    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void DDSAU::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Number of Searches      : %d\n", m_nsols);
    fprintf(pFile, "Evals per Search        : %d to %d\n", m_MinIter, m_MaxIter);
    fprintf(pFile, "Perturbation Value      : %lf\n", m_r_val);
    fprintf(pFile, "Behavioral Threshold    : %E\n", m_fmax);
    fprintf(pFile, "Parallel Searches       : %s\n", m_bParallel ? "yes" : "no");
    fprintf(pFile, "Randomize Samples       : %s\n", m_bRandomize ? "yes" : "no");
    fprintf(pFile, "Revise Previous Results : %s\n", m_bReviseAU ? "yes" : "no");

    // Write the parameter header to the file. One record is written for the solution selected from each search.
    fprintf(pFile, "Search  ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Search Evals\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void DDSAU::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the best solution found by any search
    if ((int)m_BestAlternative.size() >= m_pParamGroup->GetNumParams()) {
        SetParameterGroup(m_BestAlternative);
    }
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : DDS for Approximating Uncertainty (DDSAU)\n");
    fprintf(pFile, "Desired # of Samples    : %d\n", m_nsols);
    fprintf(pFile, "Actual # of Samples     : %d\n", m_nbhvr);
    fprintf(pFile, "Behavioral Threshold    : %E\n", m_fmax);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Evaluation the analysis resumed from, and the state of its checkpoint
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

    // Point to the summary file
    fprintf(pFile, "The selected and behavioral solutions are listed in OstOutputDDSAU.txt\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
DDSAU_Program()

Approximate the parameter uncertainty using DDS-AU.
**************************************************************************************************************************************************************/
void DDSAU_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        // Create the DDS-AU algorithm
        DDSAU* pDDSAU = new DDSAU();

        // Begin the primary worker operations. This transfers information to the secondary workers
        // and manages the solution process
        pDDSAU->Optimize();

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine
        // Create and setup the secondary worker, telling it to configure from MPI
        ModelWorker worker = ModelWorker(true);

        // Start the work in the processor
        worker.WorkMPI();

        // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
    }
} /* end DDSAU_Program() */
