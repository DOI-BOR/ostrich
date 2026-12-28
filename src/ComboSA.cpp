/**************************************************************************************************************************************************************

Simulated Annealing (SA) for combinatorial and integer (discrete) parameters. The design space is first "melted" with a random walk to estimate the initial
temperature. The system is then cooled over a series of outer iterations. Within each outer iteration, a number of transitions (moves of -1, 0 or +1 for
each parameter) are attempted and are accepted if they improve the objective or, otherwise, with a probability that decreases as the temperature drops
(Metropolis criterion). Transitions are generated in batches that are solved using the shared, asynchronous MPI work-farming functionality provided by the
Algorithm base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "ComboSA.h"

// Include C++ classes
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <utility>                                                      // std::pair, for the numbered checkpoint files

/**************************************************************************************************************************************************************
Checkpoint constants and helpers

The analysis is checkpointed to one file per outer iteration, OstCsaIteration_<i>.txt. Values are written in their shortest round-trip form so that a restored
analysis continues from exactly the state that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();   // Objective of a solution that has not been solved
constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstCsaIteration_";         // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichCsaCheckpoint";   // First keyword of every checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of an outer iteration.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int iteration) {
    return NumberedFilePath(kCheckpointStem, iteration, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(CsaCheckpointStatus status) {
    switch (status) {
        case CsaCheckpointStatus::Pending: return "pending";
        case CsaCheckpointStatus::Solves: return "solves";
        case CsaCheckpointStatus::Evaluated: return "evaluated";
        default: return "complete";
    }
}

/**************************************************************************************************************************************************************
FormatValues()

Returns a keyword and its values as one line.
**************************************************************************************************************************************************************/
std::string FormatValues(std::string_view keyword, const std::vector<double>& values) {
    return std::format("{} {}\n", keyword, FormatRoundTrip(values));
}

/**************************************************************************************************************************************************************
FormatState()

Returns the lines that describe the state carried between iterations, for the pending and evaluated sections.
**************************************************************************************************************************************************************/
std::string FormatState(const CsaState& state) {

    // Best solution
    std::string text = std::format("BestObjective {}\n", state.bestObjective);
    text += std::format("BestSolved {}\n", state.bestSolved ? 1 : 0);
    text += FormatValues("BestAlternative", state.bestAlternative);

    // Temperature schedule
    text += std::format("InitialTemperature {}\n", state.initialTemperature);
    text += std::format("CurrentTemperature {}\n", state.currentTemperature);
    text += std::format("TemperatureFactor {}\n", state.temperatureFactor);
    text += std::format("AverageEnergyChange {}\n", state.averageEnergyChange);

    // Convergence and acceptance probabilities
    text += std::format("Convergence {}\n", state.convergence);
    text += std::format("InitialProbability {}\n", state.initialProbability);
    text += std::format("CurrentProbability {}\n", state.currentProbability);

    // Counters of the model solves
    text += std::format("MeltingEvals {}\n", state.meltingEvaluations);
    text += std::format("TransitionEvals {}\n", state.transitionEvaluations);
    text += std::format("EquilibrationEvals {}\n", state.equilibrations);

    // Counters of the transitions
    text += std::format("RejectedTransitions {}\n", state.rejected);
    text += std::format("UphillTransitions {}\n", state.uphill);
    text += std::format("DownhillTransitions {}\n", state.downhill);
    text += std::format("UpperViolations {}\n", state.upperViolations);
    text += std::format("LowerViolations {}\n", state.lowerViolations);
    return text;
}

/**************************************************************************************************************************************************************
ReadCounter()

Reads the single whole number on a checkpoint line into <counter>. Returns false if it is malformed.
**************************************************************************************************************************************************************/
bool ReadCounter(std::span<const std::string> values, int& counter) {
    const std::optional<int> count = (values.size() == 1) ? ParseInt(values[0]) : std::nullopt;
    if (count) { counter = *count; }
    return count.has_value();
}

/**************************************************************************************************************************************************************
ReadStateValue()

Reads a line written by FormatState(). Returns false if the keyword is not part of the state or its value is malformed.
**************************************************************************************************************************************************************/
bool ReadStateValue(const std::string& key, std::span<const std::string> values, CsaState& state) {

    // Lines holding a list of values. The sizes are checked once the section is complete.
    std::vector<double>* list = nullptr;
    if (key == "BestAlternative") { list = &state.bestAlternative; }
    if (list) {
        std::optional<std::vector<double>> numbers = ParseDoubles(values);
        if (numbers) { *list = std::move(*numbers); }
        return numbers.has_value();
    }

    // State of the best solution, written as 1 if it was solved and 0 otherwise
    if (key == "BestSolved") {
        state.bestSolved = (values.size() == 1 && values[0] == "1");
        return state.bestSolved || (values.size() == 1 && values[0] == "0");
    }

    // Lines holding a real number
    double* number = nullptr;
    if (key == "BestObjective") { number = &state.bestObjective; }
    else if (key == "InitialTemperature") { number = &state.initialTemperature; }
    else if (key == "CurrentTemperature") { number = &state.currentTemperature; }
    else if (key == "TemperatureFactor") { number = &state.temperatureFactor; }
    else if (key == "AverageEnergyChange") { number = &state.averageEnergyChange; }
    else if (key == "Convergence") { number = &state.convergence; }
    else if (key == "InitialProbability") { number = &state.initialProbability; }
    else if (key == "CurrentProbability") { number = &state.currentProbability; }

    // Store the number
    if (number) {
        const std::optional<double> value = (values.size() == 1) ? ParseDouble(values[0]) : std::nullopt;
        if (value) { *number = *value; }
        return value.has_value();
    }

    // Counters of the model solves
    if (key == "MeltingEvals") { return ReadCounter(values, state.meltingEvaluations); }
    if (key == "TransitionEvals") { return ReadCounter(values, state.transitionEvaluations); }
    if (key == "EquilibrationEvals") { return ReadCounter(values, state.equilibrations); }

    // Counters of the transitions
    if (key == "RejectedTransitions") { return ReadCounter(values, state.rejected); }
    if (key == "UphillTransitions") { return ReadCounter(values, state.uphill); }
    if (key == "DownhillTransitions") { return ReadCounter(values, state.downhill); }
    if (key == "UpperViolations") { return ReadCounter(values, state.upperViolations); }
    if (key == "LowerViolations") { return ReadCounter(values, state.lowerViolations); }

    // The keyword is not known
    return false;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a settings, parameter or state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, CsaCheckpoint& checkpoint) {

    // Settings are kept as text, by their keyword in the input file
    if (key == "Setting") {
        if (values.size() != 2) { return false; }
        checkpoint.settings[values[0]] = values[1];
        return true;
    }

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return !values.empty();
    }

    // Bounds hold one value per parameter
    if (key == "LowerBounds" || key == "UpperBounds") {
        std::optional<std::vector<double>> bounds = ParseDoubles(values);
        if (!bounds) { return false; }
        ((key == "LowerBounds") ? checkpoint.lowerBounds : checkpoint.upperBounds) = std::move(*bounds);
        return true;
    }

    // Any other line has to be part of the state carried into the iteration
    return ReadStateValue(key, values, checkpoint.state);
}

/**************************************************************************************************************************************************************
ReadBatchValue()

Reads a line of a samples or results section into the batch. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadBatchValue(const std::string& key, std::span<const std::string> values, std::size_t numberOfParameters, CsaBatch& batch) {

    // Violation counters of the samples section
    if (key == "UpperViolations") { return ReadCounter(values, batch.upperViolations); }
    if (key == "LowerViolations") { return ReadCounter(values, batch.lowerViolations); }

    // All other lines hold numbers
    const std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers) { return false; }

    // Parameter set of the samples section
    if (key == "Sample") {
        batch.samples.push_back(*numbers);
        return numbers->size() == numberOfParameters;
    }

    // Result of a parameter set: its objective, followed by 1 or 0 if it is a transition that was accepted or rejected
    if (key != "Result" || numbers->empty() || numbers->size() > 2) { return false; }
    batch.objectives.push_back(numbers->front());
    if (numbers->size() == 2) { batch.accepted.push_back(numbers->back() == 1.00); }
    return true;
}

/**************************************************************************************************************************************************************
StateIsComplete()

Returns true if the vectors of a state have the right size.
**************************************************************************************************************************************************************/
bool StateIsComplete(const CsaState& state, std::size_t numberOfParameters) {
    return state.bestAlternative.size() == numberOfParameters;
}

} // namespace

/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. All parameters are assigned default values and then the user input file is checked for overriding values.
**************************************************************************************************************************************************************/
ComboSA::ComboSA() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    // Read simulated annealing information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile != NULL) {
        // Identify the Simulated Annealing block within the file
        if (CheckToken(pFile, "BeginSimulatedAlg", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndSimulatedAlg", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginSimulatedAlg", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndSimulatedAlg") == NULL) {

                if (strstr(line, "NumInitialTrials") != NULL) {
                    // Set the number of melting trials
                    sscanf(line, "%s %d", tmp, &m_NumMelts);
                }
                else if (strstr(line, "TemperatureScaleFactor") != NULL) {
                    // Set the temperature reduction factor
                    sscanf(line, "%s %lf", tmp, &m_TempFactor);
                }
                else if (strstr(line, "OuterIterations") != NULL) {
                    // Set the number of outer iterations
                    sscanf(line, "%s %d", tmp, &m_MaxOuter);
                }
                else if (strstr(line, "InnerIterations") != NULL) {
                    // Set the number of inner iterations
                    sscanf(line, "%s %d", tmp, &m_MaxInner);
                }
                else if (strstr(line, "ConvergenceVal") != NULL) {
                    // Set the convergence value
                    sscanf(line, "%s %lf", tmp, &m_StopVal);
                }

                // Get the next line
                line = GetNxtDataLine(pFile, inputFilename);
            }
        }
        else {
            // The simulated annealing algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    }

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the SA and it's member variables
**************************************************************************************************************************************************************/
void ComboSA::Destroy(void) {

    m_Current.clear();

    IncDtorCount();
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets a parameter set into the parameter group so that it is reflected in the log/model state.
**************************************************************************************************************************************************************/
void ComboSA::SetParameterGroup(std::vector<double> parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
GenerateRandomMove()

Displaces each parameter by -1, 0 or +1 (chosen at random), wrapping around the parameter bounds.
**************************************************************************************************************************************************************/
void ComboSA::GenerateRandomMove(std::vector<double>& parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(entryParameter);
        int upr = (int)(pParam->GetUpperBoundTransformed());
        int lwr = (int)(pParam->GetLowerBoundTransformed());
        int val = (int)(parameters[entryParameter] - lwr);
        int range = (upr - lwr);

        // Generate a random displacement
        int adj = (MyRand() % 3) - 1; // -1, 0, +1

        // Perturb parameter value
        val += adj;
        if (val < 0) val += (range + 1);
        else         val %= (range + 1);

        // If out of bounds (shouldn't happen, but check anyway)
        if (val > range) { val = range; m_NumUprViols++; }
        if (val < 0) { val = 0; m_NumLwrViols++; }

        parameters[entryParameter] = (double)(val + lwr);
    }
}

/**************************************************************************************************************************************************************
Initialize()

Evaluates the starting point, which is counted with the melting evaluations.
**************************************************************************************************************************************************************/
void ComboSA::Initialize(void) {

    // Evaluate the starting point as a batch of one parameter set
    CsaBatch batch = CreateBatch([this]() { return std::vector<std::vector<double>>{ m_BestAlternative }; });
    SolveBatch(batch);
    WriteCheckpointResults(batch);
    m_MeltCount++;

    // The starting point sets the initial best
    m_BestObjective = batch.objectives[0];
    m_bBestSolved = true;
}

/**************************************************************************************************************************************************************
Melt()

'Melts' the design space to determine the initial temperature. A random walk is taken from the starting point, and the energy change (dE) between consecutive
steps of the walk is recorded. The initial temperature is computed so that a statistically large energy increase will be accepted with ~100% probability.
That is:
   T0 = -dEmax/ln(0.99) ~ 100*dEmax
Where dEmax is computed as 3 std. deviations from the mean dE estimated from the melting trials. The steps of the walk are evaluated together.

Steps restored from a checkpoint are not generated or solved again. The walk continues from the last of them if more are needed.
**************************************************************************************************************************************************************/
void ComboSA::Melt(void) {

    std::vector<double> melts;                                              // Objectives of the melting trials
    std::vector<double> pdE;                                                // Magnitude of the energy changes
    double previousObjective = m_BestObjective;
    double dEavg = 0.00;

    // Random walk starting from the current best solution
    std::vector<double> walk = m_BestAlternative;

    // Generates the next set of steps in the walk
    const auto createSteps = [&]() {
        std::vector<std::vector<double>> samples;
        for (int entrySample = (int)melts.size(); entrySample < m_NumMelts; entrySample++) {
            GenerateRandomMove(walk);
            samples.push_back(walk);
        }
        return samples;
    };

    while ((int)melts.size() < m_NumMelts) {
        // Generate and evaluate the steps
        CsaBatch batch = CreateBatch(createSteps);
        SolveBatch(batch);
        WriteCheckpointResults(batch);
        walk = batch.samples.back();                                        // The walk continues from the last step

        // Process the steps in the order of the walk
        for (std::size_t entrySample = 0; entrySample < batch.samples.size(); entrySample++) {
            double objective = batch.objectives[entrySample];
            double dE = objective - previousObjective;
            previousObjective = objective;
            m_MeltCount++;

            // Accumulate values
            melts.push_back(objective);
            pdE.push_back(fabs(dE));
            dEavg += fabs(dE);

            // Decrease in energy, check for a new best solution
            if ((dE < 0.00) && (objective < m_BestObjective)) {
                m_BestObjective = objective;
                m_BestAlternative = batch.samples[entrySample];
            }
        }
    }

    // Average energy change
    const int numberOfMelts = (int)melts.size();
    dEavg /= (double)numberOfMelts;

    // Compute the current convergence value
    double Emed = CalcMedian(melts.data(), numberOfMelts);
    m_CurStop = CalculateConvergence(Emed);

    // Assign the initial temperature
    double dEmax = dEavg + 3.00 * CalcStdDev(pdE.data(), numberOfMelts, CENTRAL_TEND_PCTILE);
    m_CurTemp = m_InitTemp = 100.00 * dEmax;
    m_dEavg = dEavg; // store average energy change as a metric

    // If user-supplied reduction rate is not valid, compute internally
    if ((m_TempFactor >= 1.00) || (m_TempFactor <= 0.00)) {
        LogError(ERR_BAD_ARGS, "Invalid temperature reduction rate; using internally calculated value");
        m_TempFactor = pow((1.00 / m_InitTemp), 1.00 / (double)m_MaxOuter);
    }
}

/**************************************************************************************************************************************************************
Transition()

Generates a move from the current parameter set. Each parameter is perturbed to a neighboring state (-1, 0 or +1), wrapping around the parameter bounds.
**************************************************************************************************************************************************************/
std::vector<double> ComboSA::Transition(void) {

    std::vector<double> proposal = m_Current;

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(entryParameter);
        int upr = (int)(pParam->GetUpperBoundTransformed());
        int lwr = (int)(pParam->GetLowerBoundTransformed());
        int range = upr - lwr;
        int val = (int)(m_Current[entryParameter]) - lwr;

        // Determine random direction
        int dir = (MyRand() % 3) - 1;

        // Perturb parameter value
        val += dir;
        if (val < 0) val += (range + 1);
        else         val %= (range + 1);

        // Modulus arithmetic should prevent bounds violations
        if (val > range) { val = range; m_NumUprViols++; }
        if (val < 0) { val = 0; m_NumLwrViols++; }

        proposal[entryParameter] = (double)(val + lwr);
    }

    return proposal;
}

/**************************************************************************************************************************************************************
AcceptTransition()

Tests a solved transition against the acceptance criteria: the move is accepted if it decreases the objective, or if a uniform random number is less
than the acceptance probability exp(-dE/T). If the decision was already made before a warm start, <restored> holds it and no random number is drawn. Returns
true if the move is accepted.
**************************************************************************************************************************************************************/
bool ComboSA::AcceptTransition(double proposalObjective, double currentObjective, std::optional<bool> restored) {

    if (proposalObjective < currentObjective) {
        // Accept the downhill move
        m_NumDownhill++;
        return true;
    }

    // Acceptance probability
    double increase = proposalObjective - currentObjective;
    double prob = exp(-increase / m_CurTemp);

    // Test against the acceptance probability, unless the decision was restored
    bool accepted = false;
    if (restored) {
        accepted = *restored;
    }
    else {
        double r = (double)MyRand() / (double)MY_RAND_MAX;
        accepted = (prob >= r);
    }

    // Probability metrics
    m_TotProb += prob;
    m_NumProbTests++;

    // Count the uphill move or the rejection
    if (accepted) { m_NumUphill++; }
    else { m_NumAborts++; }
    return accepted;
}

/**************************************************************************************************************************************************************
Equilibrate()

Allows the system to come to equilibrium at the current temperature. This is accomplished by making a number of moves equal to m_MaxInner, starting from the
best solution. Moves are generated in batches from the current location, solved together, and then tested for acceptance in order.

Batches restored from a checkpoint are not generated or solved again, and keep their accepted moves.
**************************************************************************************************************************************************************/
void ComboSA::Equilibrate(void) {

    double currentObjective = m_BestObjective;
    std::vector<double> finner;                                             // Current objective after each transition (used in convergence test)

    // Transitions start from the best solution
    m_Current = m_BestAlternative;

    // Initialize probability metrics for this set of transitions
    m_NumProbTests = 0;
    m_TotProb = 0.00;

    // Generates a batch of transitions from the current location
    const auto createTransitions = [&]() {
        int batchSize = std::min(m_BatchSize, m_MaxInner - (int)finner.size());
        std::vector<std::vector<double>> samples;
        for (int entrySample = 0; entrySample < batchSize; entrySample++) {
            samples.push_back(Transition());
        }
        return samples;
    };

    while ((int)finner.size() < m_MaxInner) {
        // Generate and evaluate a batch of transitions
        CsaBatch batch = CreateBatch(createTransitions);
        SolveBatch(batch);
        m_TransCount += (int)batch.samples.size();

        // Accept or reject each transition in order
        std::vector<bool> decisions;
        for (std::size_t entrySample = 0; entrySample < batch.samples.size(); entrySample++) {
            // Decision that was already made, if the batch was restored
            std::optional<bool> restored;
            if (entrySample < batch.accepted.size()) { restored = batch.accepted[entrySample]; }

            // Accepted moves become the current parameter set
            const bool accepted = AcceptTransition(batch.objectives[entrySample], currentObjective, restored);
            decisions.push_back(accepted);
            if (accepted) {
                currentObjective = batch.objectives[entrySample];
                m_Current = batch.samples[entrySample];
            }
            finner.push_back(currentObjective);

            // Update the best solution
            if (currentObjective < m_BestObjective) {
                m_BestObjective = currentObjective;
                m_BestAlternative = m_Current;
            }
        }

        // Checkpoint the objectives with the decisions
        batch.accepted = decisions;
        WriteCheckpointResults(batch);
    }

    // Compute the current convergence value
    double median = CalcMedian(finner.data(), (int)finner.size());
    m_CurStop = CalculateConvergence(median);

    // Compute avg. probability of acceptance for the equilibration
    if (m_NumProbTests > 0) {
        m_CurProb = m_TotProb / (double)m_NumProbTests;
        if (m_InitProb < 0.00) { m_InitProb = m_CurProb; }
    }

    // Subsequent transitions start from the best solution
    m_Current = m_BestAlternative;
    m_EquilCount++;
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using discrete SA.

The analysis is checkpointed every outer iteration. When warm starting, the previous model solves are loaded into the cache and the analysis resumes from the
most recent checkpoint. The cache is only checked if caching is enabled in the input file; otherwise model solves that were interrupted are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void ComboSA::Optimize(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<CsaCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable Discrete Simulated Annealing checkpoint ({}) was found in {}. Warm start "
                                      "requires a previous analysis run with checkpointing.", CheckpointFilePattern(),
                                      std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();
        m_SolvesAtResume = m_NumSolves;
    }
    else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous Discrete Simulated Annealing analysis ({}) were found in {}. To resume that analysis, "
                                  "set OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Transitions are evaluated in batches, one per available worker
    m_BatchSize = numberOfMpiProcesses - 1;
    if (m_bSolveOnPrimary) { m_BatchSize++; }
    if (m_BatchSize < 1) { m_BatchSize = 1; }

    // Get the parameter bounds
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_LowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        m_UpperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }

    // Describe the settings now, because the melting operation adjusts the temperature schedule
    m_Settings = DescribeSettings();

    // Working values of the solution loop, from a new analysis or restored from the checkpoint
    LoopState state = m_bWarmStart ? RestoreCheckpoint(std::move(*checkpoint)) : StartAnalysis();

    // A warm start moved the best solution of a finished analysis inside new bounds, and no iterations are left. Replace its result.
    if (state.solveMovedBest) {
        SolveBest();
        RecordIteration();
        WriteCheckpointEvaluated();
    }

    // Main loop. A finished analysis that was resumed without more iterations goes straight past it.
    while (state.continueIterations) {

        // Start the next outer iteration, unless an interrupted one is being finished
        if (state.startIteration) {
            m_NumOuter++;
            WriteCheckpointPending();
        }

        if (m_NumOuter == 0) {
            // Iteration zero evaluates the starting point and melts the design space
            Initialize();
            Melt();
        }
        else {
            // Solve the best solution first if a warm start moved it inside new bounds
            if (!m_bBestSolved) { SolveBest(); }

            // Perform the transitions at the current temperature, then cool the system
            Equilibrate();
            m_CurTemp *= m_TempFactor;
        }

        // Write the iteration result to the log file, then checkpoint it
        RecordIteration();
        WriteCheckpointEvaluated();

        // Count the model solves needed to finish the interrupted iteration, for the ending metrics
        if (m_bResumed && m_NumOuter == m_ResumedIteration && m_ResumedStatus < CsaCheckpointStatus::Evaluated) {
            m_ResumedSolves = m_NumSolves - m_SolvesAtResume;
        }

        // Continue with a new iteration, unless the analysis is finished
        m_RestoredBatches.clear();
        m_bCheckRecord = false;
        state.startIteration = true;
        state.continueIterations = KeepIterating();
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();
}

/**************************************************************************************************************************************************************
CreateBatch()

Starts the next batch of model solves of the current iteration. The parameter sets are created by <createSamples> and checkpointed, so that a warm start solves
the same ones. If the batch was already started before a warm start it is taken from the checkpoint instead, with its results if it was solved.
**************************************************************************************************************************************************************/
CsaBatch ComboSA::CreateBatch(const std::function<std::vector<std::vector<double>>(void)>& createSamples) {

    // Position of this batch within the current iteration
    const int number = m_NumBatches;
    m_NumBatches++;

    if (number < std::ssize(m_RestoredBatches)) {
        // The parameter sets were created before the interruption, together with any bound violations
        const CsaBatch& restored = m_RestoredBatches[number];
        m_NumUprViols = restored.upperViolations;
        m_NumLwrViols = restored.lowerViolations;
        return restored;
    }

    // Create the parameter sets
    CsaBatch batch;
    batch.number = number;
    batch.samples = createSamples();

    // Creating the parameter sets can count bound violations, which belong to the batch
    batch.upperViolations = m_NumUprViols;
    batch.lowerViolations = m_NumLwrViols;
    WriteCheckpointSamples(batch);
    return batch;
}

/**************************************************************************************************************************************************************
SolveBatch()

Solves the parameter sets of a batch together, unless its results were restored from a checkpoint.
**************************************************************************************************************************************************************/
void ComboSA::SolveBatch(CsaBatch& batch) {
    if (!batch.finished) {
        batch.objectives.assign(batch.samples.size(), INFINITY);
        ManageSingleObjectiveIterations(batch.samples, 0, m_pParamGroup->GetNumParams(), batch.objectives);
    }
}

/**************************************************************************************************************************************************************
SolveBest()

Solves the best solution at its current location, after a warm start moved it inside new bounds.
**************************************************************************************************************************************************************/
void ComboSA::SolveBest(void) {

    // Solve the best solution as a batch of one parameter set
    CsaBatch batch = CreateBatch([this]() { return std::vector<std::vector<double>>{ m_BestAlternative }; });
    SolveBatch(batch);
    WriteCheckpointResults(batch);

    // Store its objective
    m_BestObjective = batch.objectives[0];
    m_bBestSolved = true;
}

/**************************************************************************************************************************************************************
KeepIterating()

Returns true if the analysis should continue after the current iteration, under the current settings. It ends once an equilibration converged or the maximum
number of outer iterations is reached. Convergence is not checked after the melting operation of iteration zero.
**************************************************************************************************************************************************************/
bool ComboSA::KeepIterating(void) {
    const bool converged = m_NumOuter > 0 && m_CurStop <= m_StopVal;
    return !converged && m_NumOuter < m_MaxOuter;
}

/**************************************************************************************************************************************************************
RecordIteration()

Sets the best solution into the parameter group and writes the current iteration to the output file. The iteration being finished by a warm start is not
written again if it was already recorded before the interruption.
**************************************************************************************************************************************************************/
void ComboSA::RecordIteration(void) {

    SetParameterGroup(m_BestAlternative);
    if (!m_bCheckRecord || !IsIterationRecorded(m_NumOuter)) {
        WriteRecord2(m_NumOuter, m_BestObjective, m_CurStop, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new analysis from the initial parameter values, and returns the working values of the solution loop. The loop starts with iteration zero, which solves
the initial values and melts the design space.
**************************************************************************************************************************************************************/
ComboSA::LoopState ComboSA::StartAnalysis(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Write the information to the primary log file
    WriteSetup2("ComboSA", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), numberOfParameters, m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Start from the initial parameter values, which have not been solved yet
    m_BestAlternative.clear();
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_BestAlternative.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetInitialValueTransformed());
    }

    // The solution loop counts the iteration as it starts, so start before iteration zero
    m_NumOuter = -1;
    return LoopState{};
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the analysis from the most recent checkpoint, and returns the working values of the solution loop. The analysis resumes from the last complete section:
- Pending or Solves: the iteration is repeated from its start, using the batches of model solves in the checkpoint.
- Evaluated:         the next iteration is started, if the analysis continues under the current settings.
- Complete:          as for Evaluated. No model solves are made unless the settings or the bounds changed so that the analysis continues.

The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are reconciled and reported:
- Settings take their values from the current input file, except that the temperature schedule is kept once the melting operation has set it.
  A new TemperatureScaleFactor is still used.
- If the bounds changed, a best solution outside them is moved inside and solved again, and an analysis that had converged continues. An unfinished iteration
  is only started again if the new bounds exclude one of its parameter sets.
**************************************************************************************************************************************************************/
ComboSA::LoopState ComboSA::RestoreCheckpoint(CsaCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    const std::string fileName = checkpoint.file.filename().string();
    std::cout << std::format("Warm start: resuming from {} ({})", fileName, CheckpointStatusName(checkpoint.status)) << std::endl;

    // The parameters must be the same, in the same order, for the vectors to have the same meaning
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", fileName), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the analysis
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool finished = checkpoint.evaluated.has_value();             // true if the iteration of the checkpoint was finished
    const double inputTempFactor = m_TempFactor;                        // Temperature reduction factor in the input file
    m_NumOuter = checkpoint.iteration;
    SetCurrentState(finished ? *checkpoint.evaluated : checkpoint.state);

    // Remember how the analysis resumed. A complete analysis stays marked as complete unless its checkpoint is updated.
    m_bResumed = true;
    m_ResumedIteration = checkpoint.iteration;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == CsaCheckpointStatus::Complete);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    std::map<std::string, bool> changed;                                // Whether each setting changed
    for (const auto& [keyword, value] : m_Settings) {
        changed[keyword] = checkpoint.settings[keyword] != value;
        if (changed[keyword]) {
            note(std::format("{} changed from {} to {}", keyword, checkpoint.settings[keyword], value));
        }
    }

    // The temperature schedule is set by the melting operation, at the end of iteration zero
    const bool melted = m_NumOuter > 0 || finished;
    const bool factorIsValid = inputTempFactor > 0.00 && inputTempFactor < 1.00;

    if (!melted) {
        // The melting operation still has to use the settings of the input file
        m_TempFactor = inputTempFactor;
    }
    else if (changed["TemperatureScaleFactor"] && factorIsValid) {
        // The factor is used directly, so a new one can be used for the rest of the analysis
        m_TempFactor = inputTempFactor;
    }
    else if (changed["TemperatureScaleFactor"]) {
        note("The temperature schedule was already set by iteration 0 and is not changed");
    }

    // More or fewer melting trials have no effect once the design space is melted
    if (melted && changed["NumInitialTrials"]) {
        note("The melting trials were already finished in iteration 0 and are not repeated");
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    bool boundsChanged = false;
    for (std::size_t entry = 0; entry < m_LowerBounds.size(); entry++) {
        // Report each parameter whose bounds changed
        if (checkpoint.lowerBounds[entry] != m_LowerBounds[entry] || checkpoint.upperBounds[entry] != m_UpperBounds[entry]) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.parameterNames[entry], checkpoint.lowerBounds[entry],
                             checkpoint.upperBounds[entry], m_LowerBounds[entry], m_UpperBounds[entry]));
        }
    }

    // Returns the parameter set after moving it inside the current bounds
    const auto moveInside = [this](std::vector<double> parameters) {
        for (std::size_t entry = 0; entry < parameters.size(); entry++) {
            parameters[entry] = std::clamp(parameters[entry], m_LowerBounds[entry], m_UpperBounds[entry]);
        }
        return parameters;
    };

    // Move the best solution inside new bounds
    bool moved = false;                                                 // true if the best solution was moved
    if (boundsChanged) {
        const std::vector<double> inside = moveInside(m_BestAlternative);
        moved = inside != m_BestAlternative;
        m_BestAlternative = inside;
    }
    if (moved) {
        m_BestObjective = kInfinity;
        m_bBestSolved = false;
        note("The best solution was outside the new bounds. It was moved inside them and will be solved again");
    }

    // An unfinished iteration can only continue if the new bounds include all of its parameter sets
    bool restartIteration = !finished && moved;
    if (!finished && boundsChanged) {
        for (const CsaBatch& batch : checkpoint.batches) {
            for (const std::vector<double>& sample : batch.samples) {
                restartIteration = restartIteration || moveInside(sample) != sample;
            }
        }
    }

    // Convergence was judged with the old bounds, so it no longer counts if the analysis can continue. It is not known for a best solution that was moved.
    if (moved || (boundsChanged && m_NumOuter < m_MaxOuter)) {
        m_CurStop = kInfinity;
    }

    // Set the best solution into the parameter group, which is used when the analysis is reported
    SetParameterGroup(m_BestAlternative);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Next step of the solution loop
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    LoopState state;
    if (finished) {
        // Continue with the next iteration, using the same test as the solution loop. If none is left, a moved solution still has to be solved.
        state.continueIterations = KeepIterating();
        state.solveMovedBest = moved && !state.continueIterations;
    }
    else if (restartIteration) {
        // Start the iteration again. The solution loop counts the iteration as it starts.
        note(std::format("Iteration {} was started again for the new bounds", m_NumOuter));
        m_NumOuter--;
    }
    else {
        // Finish the interrupted iteration, reusing its batches. It may already be recorded if one of them was solved.
        state.startIteration = false;
        m_bCheckRecord = !checkpoint.batches.empty() && checkpoint.batches.front().finished;
        m_RestoredBatches = std::move(checkpoint.batches);
    }
    return state;
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a Discrete Simulated Annealing analysis are in the working directory.
**************************************************************************************************************************************************************/
bool ComboSA::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstCsaIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string ComboSA::CheckpointFilePattern(void) {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
DescribeSettings()

Describes the settings by their keyword in the input file. A warm start compares them with those saved by the previous run to report changed settings. The
descriptions have no spaces, so that each one is a single value on a checkpoint line.
**************************************************************************************************************************************************************/
std::map<std::string, std::string> ComboSA::DescribeSettings(void) {

    // Settings that hold a number
    std::map<std::string, std::string> settings;
    settings["OuterIterations"] = std::format("{}", m_MaxOuter);
    settings["InnerIterations"] = std::format("{}", m_MaxInner);
    settings["NumInitialTrials"] = std::format("{}", m_NumMelts);
    settings["ConvergenceVal"] = std::format("{}", m_StopVal);
    settings["TemperatureScaleFactor"] = std::format("{}", m_TempFactor);
    return settings;
}

/**************************************************************************************************************************************************************
CurrentState()

Collects the lasting state of the analysis, which is carried from one iteration to the next.
**************************************************************************************************************************************************************/
CsaState ComboSA::CurrentState(void) {

    // Best solution
    CsaState state;
    state.bestObjective = m_BestObjective;
    state.bestSolved = m_bBestSolved;
    state.bestAlternative = m_BestAlternative;

    // Temperature schedule
    state.initialTemperature = m_InitTemp;
    state.currentTemperature = m_CurTemp;
    state.temperatureFactor = m_TempFactor;
    state.averageEnergyChange = m_dEavg;

    // Convergence and acceptance probabilities
    state.convergence = m_CurStop;
    state.initialProbability = m_InitProb;
    state.currentProbability = m_CurProb;

    // Counters reported in the ending metrics
    state.meltingEvaluations = m_MeltCount;
    state.transitionEvaluations = m_TransCount;
    state.equilibrations = m_EquilCount;
    state.rejected = m_NumAborts;
    state.uphill = m_NumUphill;
    state.downhill = m_NumDownhill;
    state.upperViolations = m_NumUprViols;
    state.lowerViolations = m_NumLwrViols;
    return state;
}

/**************************************************************************************************************************************************************
SetCurrentState()

Sets the lasting state of the analysis from a checkpoint.
**************************************************************************************************************************************************************/
void ComboSA::SetCurrentState(const CsaState& state) {

    // Best solution
    m_BestObjective = state.bestObjective;
    m_bBestSolved = state.bestSolved;
    m_BestAlternative = state.bestAlternative;

    // Temperature schedule
    m_InitTemp = state.initialTemperature;
    m_CurTemp = state.currentTemperature;
    m_TempFactor = state.temperatureFactor;
    m_dEavg = state.averageEnergyChange;

    // Convergence and acceptance probabilities
    m_CurStop = state.convergence;
    m_InitProb = state.initialProbability;
    m_CurProb = state.currentProbability;

    // Counters reported in the ending metrics
    m_MeltCount = state.meltingEvaluations;
    m_TransCount = state.transitionEvaluations;
    m_EquilCount = state.equilibrations;
    m_NumAborts = state.rejected;
    m_NumUphill = state.uphill;
    m_NumDownhill = state.downhill;
    m_NumUprViols = state.upperViolations;
    m_NumLwrViols = state.lowerViolations;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of the current iteration, before its first model solve. The file holds the settings and the parameters with their bounds, used to
reconcile changes to the input file when warm starting, and the state carried into the iteration.

The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous iteration is used instead.
**************************************************************************************************************************************************************/
void ComboSA::WriteCheckpointPending(void) {

    // Identify the file format and the iteration
    std::string text = std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    text += std::format("Iteration {}\n", m_NumOuter);
    text += "BeginPending\n";

    // Settings of the analysis, using the keywords of the input file
    for (const auto& [keyword, value] : m_Settings) { text += std::format("Setting {} {}\n", keyword, value); }

    // Parameters and their bounds, in the transformed space used by the search
    text += "Parameters";
    for (const std::string& name : ParameterNames()) { text += " " + name; }
    text += "\n";
    text += FormatValues("LowerBounds", m_LowerBounds);
    text += FormatValues("UpperBounds", m_UpperBounds);

    // State carried into the iteration, then close the section, which marks the file as complete enough to resume from
    text += FormatState(CurrentState());
    text += "EndPending\n";

    // Create the file. A file already present is from an earlier attempt at this iteration of the same analysis, since a new analysis does not start while
    // checkpoint files from a previous analysis are present.
    std::ofstream file(CheckpointPath(m_NumOuter), std::ios::out | std::ios::trunc);
    file << text;
    file.close();

    // A checkpoint is not required to continue the analysis, so log a problem and carry on
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to write the Discrete Simulated Annealing checkpoint {}", CheckpointPath(m_NumOuter).string()).c_str());
    }

    // A new iteration has started, so it has no batches yet and the analysis is no longer marked as complete
    m_NumBatches = 0;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file of the current iteration. The section starts on a new line, in case an interrupted update left a partial line at the
end of the file. A checkpoint is not required to continue the analysis, so a failure is logged and the analysis carries on.
**************************************************************************************************************************************************************/
void ComboSA::AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before the next model solve
    std::ofstream file(CheckpointPath(m_NumOuter), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the Discrete Simulated Annealing checkpoint {}", CheckpointPath(m_NumOuter).string()).c_str());
    }
}

/**************************************************************************************************************************************************************
WriteCheckpointSamples()

Appends the parameter sets of a batch, before they are solved. Batches are numbered from zero in each iteration.
**************************************************************************************************************************************************************/
void ComboSA::WriteCheckpointSamples(const CsaBatch& batch) {

    // The violation counters include the parameter sets of this batch
    std::string text = std::format("BeginSamples {}\n", batch.number);
    text += std::format("UpperViolations {}\n", batch.upperViolations);
    text += std::format("LowerViolations {}\n", batch.lowerViolations);

    // One parameter set on each line
    for (const std::vector<double>& sample : batch.samples) { text += FormatValues("Sample", sample); }
    text += "EndSamples\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the results of a batch, once it is solved. Each line holds the objective of a parameter set, followed by 1 or 0 if it is a transition that was accepted
or rejected. Nothing is written if the results were restored from the checkpoint, since they are already in the file.
**************************************************************************************************************************************************************/
void ComboSA::WriteCheckpointResults(const CsaBatch& batch) {

    if (batch.finished) { return; }

    std::string text = std::format("BeginResults {}\n", batch.number);
    for (std::size_t entry = 0; entry < batch.objectives.size(); entry++) {
        text += std::format("Result {}", batch.objectives[entry]);

        // Only transitions are accepted or rejected
        if (!batch.accepted.empty()) { text += batch.accepted[entry] ? " 1" : " 0"; }
        text += "\n";
    }
    text += "EndResults\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the result of the current iteration, once it is recorded. This is the state carried into the next iteration.
**************************************************************************************************************************************************************/
void ComboSA::WriteCheckpointEvaluated(void) {

    AppendToCheckpoint("BeginEvaluated\n" + FormatState(CurrentState()) + "EndEvaluated\n");

    // A completion marker has to follow this section to count
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the file of the final iteration, once the solution loop has ended.
**************************************************************************************************************************************************************/
void ComboSA::WriteCheckpointComplete(void) {
    AppendToCheckpoint("Complete\n");
    m_bCheckpointComplete = true;
}

/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, or its pending section is incomplete or malformed.

Later sections are only used if they are complete and valid, so a file that was interrupted while one was being written is read at the status of the section
before it. If a section was written again after such an interruption, the last complete one is used.
**************************************************************************************************************************************************************/
std::optional<CsaCheckpoint> ComboSA::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file
    enum class Section { None, Pending, Samples, Results, Evaluated };

    // The checkpoint being read, which remembers where it came from
    CsaCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    bool pendingComplete = false;                                       // true once the pending section has been closed
    bool valid = true;                                                  // false if any line of the current section was malformed
    bool complete = false;                                              // true if the completion marker follows the last evaluated section

    // Values of the section being read, kept until the section is known to be complete
    CsaBatch batch;                                                      // Values of a samples or results section
    CsaState evaluated;                                                  // Values of an evaluated section

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. An unreadable version or iteration is rejected below.
        if (key == kCheckpointHeader) {
            checkpoint.version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);
        } else if (key == "Iteration" && section == Section::None) {
            checkpoint.iteration = values.empty() ? -1 : ParseInt(values[0]).value_or(-1);

        // Pending section. The file cannot be used if any line in it is malformed.
        } else if (key == "BeginPending" && !pendingComplete) {
            section = Section::Pending;
        } else if (key == "EndPending" && section == Section::Pending) {
            if (!valid) { return std::nullopt; }
            pendingComplete = true;
            section = Section::None;

        // Start of a samples or results section, which holds the number of its batch
        } else if ((key == "BeginSamples" || key == "BeginResults") && pendingComplete) {
            batch = CsaBatch{};
            batch.number = -1;
            valid = ReadCounter(values, batch.number) && batch.number >= 0;
            section = (key == "BeginSamples") ? Section::Samples : Section::Results;

        // End of a samples section. The batch replaces an earlier one with the same number, and those after it.
        } else if (key == "EndSamples" && section == Section::Samples) {
            if (valid && batch.number <= std::ssize(checkpoint.batches)) {
                checkpoint.batches.resize(batch.number);
                checkpoint.batches.push_back(std::move(batch));
            }
            section = Section::None;

        // End of a results section, which must match the samples of the latest batch
        } else if (key == "EndResults" && section == Section::Results) {
            const bool matches = valid && batch.number == std::ssize(checkpoint.batches) - 1 &&
                                 batch.objectives.size() == checkpoint.batches.back().samples.size() &&
                                 (batch.accepted.empty() || batch.accepted.size() == batch.objectives.size());
            if (matches) {
                checkpoint.batches.back().objectives = std::move(batch.objectives);
                checkpoint.batches.back().accepted = std::move(batch.accepted);
                checkpoint.batches.back().finished = true;
            }
            section = Section::None;

        // Evaluated section, which must be followed by the completion marker for that to count
        } else if (key == "BeginEvaluated" && pendingComplete) {
            evaluated = CsaState{};
            valid = true;
            section = Section::Evaluated;
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            if (valid && StateIsComplete(evaluated, checkpoint.parameterNames.size())) {
                checkpoint.evaluated = std::move(evaluated);
            }
            complete = false;
            section = Section::None;
        } else if (key == "Complete" && section == Section::None) {
            complete = checkpoint.evaluated.has_value();

        // Values within a section
        } else if (section == Section::Pending) {
            valid = valid && ReadPendingValue(key, values, checkpoint);
        } else if (section == Section::Samples || section == Section::Results) {
            valid = valid && ReadBatchValue(key, values, checkpoint.parameterNames.size(), batch);
        } else if (section == Section::Evaluated) {
            valid = valid && ReadStateValue(key, values, evaluated);
        }

        // Any other line was left by an interrupted update and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || checkpoint.iteration < 0 || !pendingComplete) { return std::nullopt; }

    // Every vector must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.lowerBounds.size() != numberOfParameters || checkpoint.upperBounds.size() != numberOfParameters ||
        !StateIsComplete(checkpoint.state, numberOfParameters)) {
        return std::nullopt;
    }

    // Status of the file, given by its last complete section
    if (complete) { checkpoint.status = CsaCheckpointStatus::Complete; }
    else if (checkpoint.evaluated) { checkpoint.status = CsaCheckpointStatus::Evaluated; }
    else if (!checkpoint.batches.empty() && checkpoint.batches.front().finished) { checkpoint.status = CsaCheckpointStatus::Solves; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the most recent usable checkpoint. If the file of the most recent iteration is incomplete or unreadable, for example because the analysis was interrupted
while it was being written, the previous iteration is used instead. Returns nothing if no file can be used.
**************************************************************************************************************************************************************/
std::optional<CsaCheckpoint> ComboSA::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::sort(files.rbegin(), files.rend());

    // Use the first file that can be read and agrees with its file name
    for (const auto& [iteration, path] : files) {
        std::optional<CsaCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->iteration == iteration) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which iteration was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }
    return std::nullopt;
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void ComboSA::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Max Outer Iterations    : %d\n", m_MaxOuter);
    fprintf(pFile, "Inner Iterations        : %d\n", m_MaxInner);
    fprintf(pFile, "Melting Trials          : %d\n", m_NumMelts);
    fprintf(pFile, "Temperature Reduction   : %.2lf%%\n", m_TempFactor * 100.0);

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Convergence\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void ComboSA::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    double sd = ((m_InitTemp / 100.00) - m_dEavg) / 3.00;
    double p = exp(-m_dEavg / m_CurTemp);
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Simulated Annealing for Discrete Parameters\n");
    fprintf(pFile, "Desired Convergence Val : %E\n", m_StopVal);
    fprintf(pFile, "Actual Convergence Val  : %E\n", m_CurStop);
    fprintf(pFile, "Max Outer Iterations    : %d\n", m_MaxOuter);
    fprintf(pFile, "Actual Outer Iterations : %d\n", m_NumOuter);
    fprintf(pFile, "Inner Iterations        : %d\n", m_MaxInner);
    fprintf(pFile, "Temperature Reduction   : %.2lf%%\n", m_TempFactor * 100.0);
    fprintf(pFile, "Initial Temperature     : %.2lf\n", m_InitTemp);
    fprintf(pFile, "Avg. Energy Change      : %.2lf\n", m_dEavg);
    fprintf(pFile, "Std. Dev. Energy Change : %.2lf\n", sd);
    fprintf(pFile, "Final Temperature       : %.2lf\n", m_CurTemp);
    fprintf(pFile, "Initial Pr[Acc]         : %.2lf%%\n", m_InitProb * 100.0);
    fprintf(pFile, "Actual Final Pr[Acc]    : %.2lf%%\n", m_CurProb * 100.0);
    fprintf(pFile, "Expected Final Pr[Acc]  : %.2lf%%\n", p * 100.0);
    fprintf(pFile, "Melting Evals           : %d\n", m_MeltCount);
    fprintf(pFile, "Transition Evals        : %d\n", m_TransCount);
    fprintf(pFile, "Equilibration Evals     : %d\n", m_EquilCount);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);
    fprintf(pFile, "Rejected Transitions    : %d\n", m_NumAborts);
    fprintf(pFile, "Uphill Transitions      : %d\n", m_NumUphill);
    fprintf(pFile, "Downhill Transitions    : %d\n", m_NumDownhill);
    fprintf(pFile, "Upper Violations        : %d\n", m_NumUprViols);
    fprintf(pFile, "Lower Violations        : %d\n", m_NumLwrViols);

    if (m_CurStop <= m_StopVal) {
        fprintf(pFile, "Algorithm successfully converged on a solution\n");
    }
    else {
        fprintf(pFile, "Algorithm failed to converge on a solution, more outer iterations may be needed\n");
    }

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the analysis resumed from, and the state of its checkpoint
        std::string text = std::format("\nWarm Start              : Resumed from iteration {} ({})\n", m_ResumedIteration,
                                       CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish an interrupted iteration. Solves found in the cache are not counted.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Solves       : {} model solves to finish iteration {}\n", m_ResumedSolves, m_ResumedIteration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
CSA_Program()

Optimize the model using discrete (combinatorial) SA.
**************************************************************************************************************************************************************/
void CSA_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the discrete simulated annealing algorithm
       ComboSA *CSA = new ComboSA();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       CSA->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
} /* end CSA_Program() */
