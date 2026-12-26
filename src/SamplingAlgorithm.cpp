/**************************************************************************************************************************************************************

An implementation of a sampling algorithm, loosely based on Big Bang-Big Crunch (BB-BC). An initial set of Latin Hypercube samples is evaluated, and each
subsequent iteration samples the space around the current best solution using a search radius that shrinks as the analysis progresses. The samples of each
iteration are solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "SamplingAlgorithm.h"

// Include custom classes
#include "WriteUtility2.h"                                              // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <functional>                                                   // std::ranges::greater, for ordering checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <utility>                                                      // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants

The search is checkpointed to one file per iteration, OstSmpIteration_<i>.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so that a
restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstSmpIteration_";        // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichSmpCheckpoint";  // First keyword of every checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of an iteration.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int iteration) {
    return NumberedFilePath(kCheckpointStem, iteration, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(SmpCheckpointStatus status) {
    switch (status) {
        case SmpCheckpointStatus::Pending: return "pending";
        case SmpCheckpointStatus::Evaluated: return "evaluated";
        case SmpCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file of an iteration, creating the file if needed. A checkpoint is not required to continue the search, so a failure is
logged and the search carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool AppendToCheckpoint(int iteration, const std::string& section) {

    // Start on a new line if the file already exists, in case an interrupted update left a partial line at its end
    const std::filesystem::path path = CheckpointPath(iteration);
    const bool exists = std::filesystem::exists(path);

    // Write the whole section at once, then close the file so that it is on disk before any model is solved
    std::ofstream file(path, std::ios::out | std::ios::app);
    file << (exists ? "\n" : "") << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the sampling checkpoint {}", path.string()).c_str());
        return false;
    }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Initializes the sampling algorithm. First, all parameters are assigned default values and then the user input file is checked for overriding values. The
sampling schedule (number of iterations and samples per iteration) is computed from the evaluation budget once it is known.
**************************************************************************************************************************************************************/
SamplingAlgorithm::SamplingAlgorithm() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    int numberOfParameters = m_pParamGroup->GetNumParams();
    IroncladString inputFilename = GetInFileName();

    // Read sampling algorithm information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile != NULL) {
        // Identify the Sampling Algorithm block within the file
        if (CheckToken(pFile, "BeginSamplingAlg", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndSamplingAlg", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginSamplingAlg", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndSamplingAlg") == NULL) {

                if (strstr(line, "MaxEvaluations") != NULL) {
                    // Set the evaluation budget
                    sscanf(line, "%s %d", tmp, &m_MaxEvals);
                    if (m_MaxEvals < 1) { m_MaxEvals = 1; }
                }

                // Get the next line
                line = GetNxtDataLine(pFile, inputFilename);
            }
        }
        else {
            // The sampling algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    }

    // Split the evaluation budget into iterations and samples per iteration
    m_MaxIter = (int)(sqrt((double)m_MaxEvals));
    m_NumSamples = m_MaxEvals / m_MaxIter;
    m_NumExtra = m_MaxEvals - (m_MaxIter * m_NumSamples);

    // Initialize the per-parameter bounds, standard deviations and forward weights
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParameter);
        double lwr = temp->GetLowerBoundTransformed();
        double upr = temp->GetUpperBoundTransformed();

        m_Lwr.push_back(lwr);
        m_Upr.push_back(upr);
        m_SD.push_back(0.25 * (upr - lwr));
        m_Fwd.push_back(0.50);
    }

    // TODO: port support for user-defined evaluations via a BeginInitParams/EndInitParams block, similar to what the
    // pre-refactor SamplingAlgorithm supported. This has not yet been ported to the new Algorithm-based structure
    // (GeneticAlgorithm and ParticleSwarm have the same limitation currently).

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the sampling algorithm and it's member variables
**************************************************************************************************************************************************************/
void SamplingAlgorithm::Destroy(void) {

    m_Lwr.clear();
    m_Upr.clear();
    m_SD.clear();
    m_Fwd.clear();

    IncDtorCount();
}

/**************************************************************************************************************************************************************
CreateInitialSample()

Creates the initial set of samples using Latin Hypercube sampling across the parameter bounds.
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> SamplingAlgorithm::CreateInitialSample(int sampleSize) {

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Use Latin Hypercube to initialize the space
    LatinHypercube* pLHS = new LatinHypercube(sampleSize, numberOfParameters, sampleSize);
    MEM_CHECK(pLHS);

    // Fill the array from the LHS object
    pLHS->CreateUniformSample(m_Lwr.data(), m_Upr.data());
    std::vector<std::vector<double>> samples = pLHS->GetSampleMatrix();

    // Cleanup the memory
    delete pLHS;

    // Return to the calling function
    return samples;
}

/**************************************************************************************************************************************************************
CreateSample()

Creates a set of random samples around the current best solution. Each parameter is displaced in a random direction (biased by the forward weights) by a
random fraction of the search radius, which shrinks linearly over the course of the analysis and is limited so that samples remain within the bounds.

The pre-refactor algorithm generated and solved samples one at a time, reversing the forward weights after every sample that did not improve the best
solution. All samples of an iteration are now generated before any are solved, so the weights are reversed between consecutive samples here to reproduce
the sequential behavior for an iteration without improvement.
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> SamplingAlgorithm::CreateSample(int sampleSize) {

    int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<std::vector<double>> samples;

    for (int entrySample = 0; entrySample < sampleSize; entrySample++) {
        std::vector<double> temp;

        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            double best = m_BestAlternative[entryParameter];
            double fwd = m_Fwd[entryParameter];
            if ((entrySample % 2) == 1) { fwd = 1.00 - fwd; }

            // Compute the direction of displacement
            double sign, maxAlpha;
            double r = (double)MyRand() / (double)MY_RAND_MAX;
            if (r < fwd) {
                sign = +1.00;
                maxAlpha = (m_Upr[entryParameter] - best) / m_SD[entryParameter]; // max positive displacement
            }
            else {
                sign = -1.00;
                maxAlpha = (best - m_Lwr[entryParameter]) / m_SD[entryParameter]; // max negative displacement
            }

            // Compute the magnitude of displacement
            double alpha = m_Radius * ((m_MaxIter - (m_CurIter - 1)) / (double)m_MaxIter);
            if (alpha > maxAlpha) { alpha = maxAlpha; }
            r = (double)MyRand() / (double)MY_RAND_MAX;
            alpha *= r;
            m_NumRandoms += 2;                                          // One number for the direction and one for the magnitude

            temp.push_back(best + (sign * alpha * m_SD[entryParameter]));
        }

        samples.push_back(temp);
    }

    // Return to the calling function
    return samples;
}

/**************************************************************************************************************************************************************
UpdateBest()

Processes a set of solved samples in order. A sample that improves on the best solution becomes the new best, the standard deviations are rescaled from it,
and the forward weights are pointed in the direction that produced the improvement. A sample that does not improve on the best solution reverses the
forward weights.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::UpdateBest(std::vector<std::vector<double>> samples, std::vector<double> objectives) {

    int numberOfParameters = m_pParamGroup->GetNumParams();

    for (int entrySample = 0; entrySample < (int)samples.size(); entrySample++) {
        if (m_BestAlternative.empty() || objectives[entrySample] < m_BestObjective) {
            // The sample is the new best solution
            std::vector<double> previousBest = m_BestAlternative;
            m_BestObjective = objectives[entrySample];
            m_BestAlternative = samples[entrySample];

            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                m_SD[entryParameter] = m_BestAlternative[entryParameter] * ((m_MaxIter - m_CurIter) / (double)m_MaxIter);

                // Point the forward weights in the direction of improvement (unchanged for the first solution)
                if (!previousBest.empty()) {
                    if (m_BestAlternative[entryParameter] < previousBest[entryParameter]) { m_Fwd[entryParameter] = 0.00; }
                    else { m_Fwd[entryParameter] = 1.00; }
                }
            }
        }
        else {
            // Reverse direction
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                m_Fwd[entryParameter] = 1.00 - m_Fwd[entryParameter];
            }
        }
    }
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets values into the parameter group, which is used when the results are written.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::SetParameterGroup(const std::vector<double>& parameters) {
    for (std::size_t entryParameter = 0; entryParameter < parameters.size(); entryParameter++) {
        m_pParamGroup->GetParamPtr((int)entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a sampling analysis are in the working directory.
**************************************************************************************************************************************************************/
bool SamplingAlgorithm::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstSmpIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string SamplingAlgorithm::CheckpointFilePattern(void) {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
DescribeState()

Formats the state that is carried from one iteration to the next. The pending and evaluated sections both hold these lines.
**************************************************************************************************************************************************************/
std::string SamplingAlgorithm::DescribeState(void) {

    // Samples and random numbers used so far
    std::string text = std::format("Evaluations {}\n", m_AlgCount);
    text += std::format("RandomNumbers {}\n", m_NumRandoms);

    // Best solution, which is empty before the initial samples are solved (no space is written after the keyword then)
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative" + std::string(m_BestAlternative.empty() ? "" : " ") + FormatRoundTrip(m_BestAlternative) + "\n";

    // Size and direction of the search
    text += "StandardDeviations " + FormatRoundTrip(m_SD) + "\n";
    text += "ForwardWeights " + FormatRoundTrip(m_Fwd) + "\n";
    return text;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Writes the pending section of the current iteration: the setup, the state of the search, and the samples that are about to be solved. If the file already
exists, the section is added to it and replaces the sections before it when reading. This happens when an interrupted iteration is resumed with a changed
setup.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::WriteCheckpointPending(void) {

    // Identify the file format and the iteration
    std::string text = std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    text += std::format("Iteration {}\n", m_CurIter);
    text += "BeginPending\n";

    // Evaluation budget, using the same keyword as the input file, and the schedule in use
    text += std::format("MaxEvaluations {}\n", m_MaxEvals);
    text += std::format("MaxIterations {}\n", m_MaxIter);
    text += std::format("SamplesPerIteration {}\n", m_NumSamples);
    text += std::format("ExtraSamples {}\n", m_NumExtra);

    // Parameter names, each preceded by a space
    text += "Parameters";
    for (const std::string& name : ParameterNames()) {
        text += " " + name;
    }

    // Parameter bounds, then the state of the search
    text += "\nLowerBounds " + FormatRoundTrip(m_Lwr) + "\n";
    text += "UpperBounds " + FormatRoundTrip(m_Upr) + "\n";
    text += DescribeState();

    // Write each sample on its own line, identified by its index in the iteration
    for (std::size_t entrySample = 0; entrySample < m_Samples.size(); entrySample++) {
        text += std::format("Sample {} {}\n", entrySample, FormatRoundTrip(m_Samples[entrySample]));
    }

    // Close the section, which marks the file as complete enough to resume from
    text += "EndPending\n";
    AppendToCheckpoint(m_CurIter, text);

    // A new iteration has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the state of the search after an iteration, once the iteration has been solved and recorded.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::WriteCheckpointEvaluated(int iteration) {
    AppendToCheckpoint(iteration, "BeginEvaluated\n" + DescribeState() + "EndEvaluated\n");
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final iteration, once the analysis has ended.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::WriteCheckpointComplete(int iteration) {
    m_bCheckpointComplete = AppendToCheckpoint(iteration, "Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of a checkpoint file, given its keyword and the values that follow it, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadStateValue()

Reads a line written by DescribeState().
**************************************************************************************************************************************************************/
bool ReadStateValue(const std::string& key, std::span<const std::string> values, SmpState& state) {

    // Every line holds one or more numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers) { return false; }

    // Lines holding one value per parameter. The best solution is empty before the initial samples are solved.
    if (key == "BestAlternative") { state.bestAlternative = std::move(*numbers); return true; }
    if (key == "StandardDeviations") { state.standardDeviations = std::move(*numbers); return true; }
    if (key == "ForwardWeights") { state.forwardWeights = std::move(*numbers); return true; }

    // The remaining lines hold a single number
    if (numbers->size() != 1) { return false; }
    if (key == "Evaluations") { state.evaluations = static_cast<int>(numbers->front()); }
    else if (key == "RandomNumbers") { state.randomNumbers = static_cast<long long>(numbers->front()); }
    else if (key == "BestObjective") { state.bestObjective = numbers->front(); }
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, SmpCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.setup.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Everything else is numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers) { return false; }

    // Bounds, which hold one value per parameter
    if (key == "LowerBounds") { checkpoint.setup.lowerBounds = std::move(*numbers); return true; }
    if (key == "UpperBounds") { checkpoint.setup.upperBounds = std::move(*numbers); return true; }

    // Samples, which hold an index followed by one value per parameter. They are written in order, so each index must follow the one before it.
    if (key == "Sample") {
        if (numbers->empty() || numbers->front() != static_cast<double>(checkpoint.samples.size())) { return false; }
        checkpoint.samples.emplace_back(numbers->begin() + 1, numbers->end());
        return true;
    }

    // Evaluation budget and schedule, which are single whole numbers
    int* setting = nullptr;
    if (key == "MaxEvaluations") { setting = &checkpoint.setup.maxEvaluations; }
    else if (key == "MaxIterations") { setting = &checkpoint.setup.maxIterations; }
    else if (key == "SamplesPerIteration") { setting = &checkpoint.setup.numSamples; }
    else if (key == "ExtraSamples") { setting = &checkpoint.setup.numExtra; }

    // The remaining lines are the state of the search
    if (setting == nullptr) { return ReadStateValue(key, values, checkpoint.state); }
    if (numbers->size() != 1) { return false; }
    *setting = static_cast<int>(numbers->front());
    return true;
}

/**************************************************************************************************************************************************************
IsStateConsistent()

Returns true if the state holds one value for each parameter. The best solution may be empty if it is not required.
**************************************************************************************************************************************************************/
bool IsStateConsistent(const SmpState& state, std::size_t numberOfParameters, bool bestRequired) {
    const bool bestConsistent = state.bestAlternative.size() == numberOfParameters || (state.bestAlternative.empty() && !bestRequired);
    return bestConsistent && state.standardDeviations.size() == numberOfParameters && state.forwardWeights.size() == numberOfParameters;
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, has no complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored. If the evaluated section was
interrupted, the file is read as pending. If the file holds more than one pending section, the last one replaces the sections before it.
**************************************************************************************************************************************************************/
std::optional<SmpCheckpoint> SamplingAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Contents of the file, and the section being read. The latter is discarded if the section is never closed.
    SmpCheckpoint checkpoint;                                           // Contents up to the last complete section
    SmpCheckpoint scratch;                                              // Section being read

    // State of the reader
    std::string section;                                                // Name of the section the current line belongs to, empty between sections
    int version = 0;                                                    // Version of the file format
    int iteration = -1;                                                 // Iteration given in the file
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. Unreadable values are rejected below. A header also ends a section that was interrupted.
        if (key == kCheckpointHeader) {
            version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);
            section.clear();
        } else if (key == "Iteration" && section.empty()) {
            iteration = values.empty() ? -1 : ParseInt(values[0]).value_or(-1);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending" || key == "BeginEvaluated") {
            section = key.substr(std::string_view("Begin").size());
            scratch = SmpCheckpoint{};
            valid = true;

        // End of the pending section, which replaces everything before it
        } else if (key == "EndPending" && section == "Pending") {
            if (!valid) { return std::nullopt; }
            checkpoint = std::move(scratch);
            started = true;
            section.clear();

        // End of the evaluated section, which replaces the state
        } else if (key == "EndEvaluated" && section == "Evaluated") {
            if (!valid || !started) { return std::nullopt; }
            checkpoint.state = std::move(scratch.state);
            checkpoint.status = SmpCheckpointStatus::Evaluated;
            section.clear();

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete" && section.empty()) {
            if (checkpoint.status == SmpCheckpointStatus::Evaluated) { checkpoint.status = SmpCheckpointStatus::Complete; }

        // Values of the current section
        } else if (section == "Pending") {
            valid = valid && ReadPendingValue(key, values, scratch);
        } else if (section == "Evaluated") {
            valid = valid && ReadStateValue(key, values, scratch.state);
        }

        // Any other line was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (version != kCheckpointVersion || !started) { return std::nullopt; }

    // Every vector must hold one value per parameter, and there must be samples to solve
    const std::size_t numberOfParameters = checkpoint.setup.parameterNames.size();
    const auto sized = [numberOfParameters](const std::vector<double>& vector) { return vector.size() == numberOfParameters; };
    if (numberOfParameters == 0 || !sized(checkpoint.setup.lowerBounds) || !sized(checkpoint.setup.upperBounds) || checkpoint.samples.empty() ||
        !std::ranges::all_of(checkpoint.samples, sized)) {
        return std::nullopt;
    }

    // The schedule must be usable. The best solution is only missing before the initial samples are solved.
    const bool bestRequired = iteration > 0 || checkpoint.status != SmpCheckpointStatus::Pending;
    if (checkpoint.setup.numSamples < 1 || checkpoint.setup.maxIterations < 1 || !IsStateConsistent(checkpoint.state, numberOfParameters, bestRequired)) {
        return std::nullopt;
    }

    // Return the checkpoint to the calling function
    checkpoint.file = path;
    checkpoint.version = version;
    checkpoint.iteration = iteration;
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the checkpoint of the most recent iteration. If that file is incomplete or unreadable, for example because the analysis was interrupted while it was
being written, the checkpoint of the previous iteration is used instead. Returns nothing if no usable checkpoint is found.
**************************************************************************************************************************************************************/
std::optional<SmpCheckpoint> SamplingAlgorithm::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, std::ranges::greater{}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    for (const auto& [iteration, path] : files) {
        std::optional<SmpCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->iteration == iteration) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which iteration was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }

    // No usable checkpoint was found
    return std::nullopt;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output file is started, and the initial Latin Hypercube samples are created and checkpointed as the pending state of iteration 0. The
samples are solved by Optimize().
**************************************************************************************************************************************************************/
void SamplingAlgorithm::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("SamplingAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(),
                GetNumObservations());
    WriteStartingMetrics();

    // Create the initial samples
    m_CurIter = 0;
    m_Samples = CreateInitialSample(m_NumSamples + m_NumExtra);
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- If MaxEvaluations changed, the number of samples per iteration is kept and the number of iterations is changed to use the new budget. The search radius
  follows the new number of iterations, so raising the budget widens the search again.
- If the parameter bounds changed, interrupted samples are moved inside the new bounds. If the best solution is outside them, it is moved inside and solved
  again as the first sample of the next iteration. If no iterations are left, one more is added for it.
The samples of the next iteration are left in m_Samples if they were restored or include a moved best solution.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::RestoreCheckpoint(SmpCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} ({})", checkpoint.file.filename().string(), CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, for the samples to have the same meaning
    if (checkpoint.setup.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool pending = checkpoint.status == SmpCheckpointStatus::Pending; // true if the samples of the iteration still have to be solved
    m_CurIter = pending ? checkpoint.iteration : checkpoint.iteration + 1;
    m_AlgCount = checkpoint.state.evaluations;

    // Best solution, with the size and direction of the search around it
    m_BestObjective = checkpoint.state.bestObjective;
    m_BestAlternative = std::move(checkpoint.state.bestAlternative);
    m_SD = std::move(checkpoint.state.standardDeviations);
    m_Fwd = std::move(checkpoint.state.forwardWeights);

    // Samples of an interrupted iteration
    if (pending) { m_Samples = std::move(checkpoint.samples); }

    // The random sequence starts again from the seed when OSTRICH is started, so skip the numbers that were already used
    m_NumRandoms = checkpoint.state.randomNumbers;
    for (long long entryNumber = 0; entryNumber < m_NumRandoms; entryNumber++) {
        MyRand();
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Evaluation budget
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Keep the schedule of the previous run
    m_MaxIter = checkpoint.setup.maxIterations;
    m_NumSamples = checkpoint.setup.numSamples;
    m_NumExtra = checkpoint.setup.numExtra;

    if (checkpoint.setup.maxEvaluations != m_MaxEvals) {
        // An interrupted iteration is always completed. Its samples are counted, since the initial iteration is larger than the others.
        const int numWaiting = (int)m_Samples.size();
        const int iterationsStarted = m_CurIter + (pending ? 1 : 0);

        // Use the rest of the new budget for whole iterations of the same size
        const int remaining = std::max(0, m_MaxEvals - m_AlgCount - numWaiting);
        m_MaxIter = iterationsStarted + (remaining / m_NumSamples);
        note(std::format("MaxEvaluations changed from {} to {}; the number of iterations changed from {} to {}", checkpoint.setup.maxEvaluations, m_MaxEvals,
                         checkpoint.setup.maxIterations, m_MaxIter));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    bool boundsChanged = false;                                         // true if any parameter's bounds changed
    for (std::size_t entryParameter = 0; entryParameter < m_Lwr.size(); entryParameter++) {
        // Report each parameter whose bounds changed
        if (m_Lwr[entryParameter] != checkpoint.setup.lowerBounds[entryParameter] || m_Upr[entryParameter] != checkpoint.setup.upperBounds[entryParameter]) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.setup.parameterNames[entryParameter],
                             checkpoint.setup.lowerBounds[entryParameter], checkpoint.setup.upperBounds[entryParameter],
                             m_Lwr[entryParameter], m_Upr[entryParameter]));
        }
    }

    if (boundsChanged) {
        // Returns a copy of a parameter set, moved inside the current bounds
        const auto clampToBounds = [this](std::vector<double> values) {
            for (std::size_t entryParameter = 0; entryParameter < values.size(); entryParameter++) {
                values[entryParameter] = std::clamp(values[entryParameter], m_Lwr[entryParameter], m_Upr[entryParameter]);
            }
            return values;
        };

        // Move the interrupted samples inside the bounds
        for (std::vector<double>& sample : m_Samples) {
            sample = clampToBounds(sample);
        }

        // A best solution that has to move was never solved at its new position, so it loses its objective
        if (const std::vector<double> moved = clampToBounds(m_BestAlternative); moved != m_BestAlternative) {
            m_BestAlternative = moved;
            m_BestObjective = std::numeric_limits<double>::infinity();
            note("The previous best solution is outside the new bounds. It was moved inside them and will be solved again");

            // Create the samples of the next iteration now, if there is one, and solve the best solution first
            if (m_Samples.empty() && m_CurIter < m_MaxIter) { m_Samples = CreateSample(m_NumSamples); }
            m_Samples.insert(m_Samples.begin(), m_BestAlternative);
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the search resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedIteration = checkpoint.iteration;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == SmpCheckpointStatus::Complete);

    if (!m_Samples.empty()) {
        // Waiting samples are always solved, so the schedule must include their iteration
        m_MaxIter = std::max(m_MaxIter, m_CurIter + 1);

        // Checkpoint the samples again if anything about them or the setup changed
        if (!m_WarmStartNotes.empty()) { WriteCheckpointPending(); }
    }
}

/**************************************************************************************************************************************************************
EvaluateIteration()

Solves the waiting samples, revises the best solution, and records the result as the current iteration. The record is skipped if writeRecord is false, which is
used when a resumed iteration was already recorded before the analysis was interrupted.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::EvaluateIteration(bool writeRecord) {

    const double previousBest = m_BestObjective;

    // Evaluate the samples. This is dispatched across all available MPI workers by the base class.
    std::vector<double> objectives(m_Samples.size(), INFINITY);
    ManageSingleObjectiveIterations(m_Samples, 0, m_pParamGroup->GetNumParams(), objectives);
    m_AlgCount += (int)m_Samples.size();

    // Revise the best solution, the standard deviations and the forward weights
    UpdateBest(m_Samples, objectives);

    // Compute the relative change (percent) in the best objective. There is nothing to compare with if there was no solved best solution.
    double relativeChange = 100.00;
    if (std::isfinite(previousBest)) {
        relativeChange = fabs(100.00 * ((previousBest - m_BestObjective) / previousBest));
    }

    // Write the iteration result to the log file, with the best solution in the parameter group
    SetParameterGroup(m_BestAlternative);
    if (writeRecord) {
        WriteRecord2(m_CurIter, m_BestObjective, relativeChange, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }

    // Checkpoint the result. The next iteration needs new samples.
    WriteCheckpointEvaluated(m_CurIter);
    m_Samples.clear();
    m_CurIter++;
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using the sampling algorithm.

The search is checkpointed every iteration. When warm starting, the previous model solves are loaded into the cache, the search is restored from the most recent
checkpoint, and an iteration that was interrupted is completed before the search continues. The cache is only checked if caching is enabled in the input file;
otherwise the interrupted iteration is solved again in full.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<SmpCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Find the most recent checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable sampling checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous sampling analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Restore the previous search, or start a new one with the initial samples
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }

    // Solve the samples that are already waiting: the initial samples of a new search, or those left by the restore
    if (!m_Samples.empty()) {
        const int solvesBefore = m_NumSolves;
        const int numWaiting = (int)m_Samples.size();
        EvaluateIteration(!m_bResumed || !IsIterationRecorded(m_CurIter));

        // Count the solves needed to finish the iteration, for the ending metrics
        if (m_bResumed) {
            m_ResumedSolves = m_NumSolves - solvesBefore;
            m_ResumedSamples = numWaiting;
        }
    }

    // Main optimization loop. Each iteration samples the space around the current best solution.
    while (m_CurIter < m_MaxIter) {
        m_Samples = CreateSample(m_NumSamples);
        WriteCheckpointPending();
        EvaluateIteration(true);
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete(m_CurIter - 1);
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();

} /* end Optimize() */

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the sampling algorithm.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Max Evaluations         : %d\n", m_MaxEvals);
    fprintf(pFile, "Max Iterations          : %d\n", m_MaxIter);
    fprintf(pFile, "Samples per Iteration   : %d\n", m_NumSamples);
    fprintf(pFile, "Extra Initial Samples   : %d\n", m_NumExtra);

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "RelativeChange\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void SamplingAlgorithm::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Write the result information, with the best solution in the parameter group
    SetParameterGroup(m_BestAlternative);
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Sampling Method\n");
    fprintf(pFile, "Max Evaluations         : %d\n", m_MaxEvals);
    fprintf(pFile, "Iterations              : %d\n", m_CurIter);
    fprintf(pFile, "Samples per Iteration   : %d\n", m_NumSamples);
    fprintf(pFile, "Extra Samples           : %d\n", m_NumExtra);
    fprintf(pFile, "Algorithm Evals         : %d\n", m_AlgCount);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed from iteration {} ({})\n", m_ResumedIteration,
                                       CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish the waiting samples. Fewer than the number of samples means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            const int iteration = (m_ResumedStatus == SmpCheckpointStatus::Pending) ? m_ResumedIteration : m_ResumedIteration + 1;
            text += std::format("Warm Start Model Solves : {} of {} samples solved to complete iteration {}\n", m_ResumedSolves, m_ResumedSamples, iteration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    fprintf(pFile, "\nParameter Standard Deviations (final estimate)\n");
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->Write(pFile, WRITE_BNR);
        fprintf(pFile, " : %E\n", m_SD[entryParameter]);
    }

    fprintf(pFile, "\nParameter Forward Weights (at final iteration)\n");
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->Write(pFile, WRITE_BNR);
        fprintf(pFile, " : %E\n", m_Fwd[entryParameter]);
    }

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
SMP_Program()

Optimize the model using the sampling algorithm.
**************************************************************************************************************************************************************/
void SMP_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the sampling algorithm
       SamplingAlgorithm *Sampler = new SamplingAlgorithm();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       Sampler->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
} /* end SMP_Program() */
