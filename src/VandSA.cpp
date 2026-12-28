/**************************************************************************************************************************************************************

Simulated Annealing (SA) based on: Vanderbilt and Louie. 1984. "A Monte Carlo Simulated Annealing Approach to Optimization over Continuous Variables".
Journal of Computational Physics. vol. 56, pg. 259-271. The design space is first "melted" with a random walk to estimate the initial temperature. The system
is then cooled over a series of outer iterations. Within each outer iteration, a number of transitions are attempted and accepted according to the Metropolis
criterion. With the Vanderbilt-Louie transition method, the step distribution is adapted after each outer iteration using the covariance of the accepted
parameter sets. Transitions are generated in batches that are solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm
base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "VandSA.h"

// Include C++ classes
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <utility>                                                      // std::pair, for the numbered checkpoint files

/**************************************************************************************************************************************************************
Checkpoint constants and helpers

The analysis is checkpointed to one file per outer iteration, OstVsaIteration_<i>.txt. Values are written in their shortest round-trip form so that a restored
analysis continues from exactly the state that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();   // Objective of a solution that has not been solved
constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstVsaIteration_";         // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichVsaCheckpoint";   // First keyword of every checkpoint file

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
std::string_view CheckpointStatusName(VsaCheckpointStatus status) {
    switch (status) {
        case VsaCheckpointStatus::Pending: return "pending";
        case VsaCheckpointStatus::Solves: return "solves";
        case VsaCheckpointStatus::Evaluated: return "evaluated";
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
std::string FormatState(const VsaState& state) {

    // Best solution
    std::string text = std::format("BestObjective {}\n", state.bestObjective);
    text += std::format("BestSolved {}\n", state.bestSolved ? 1 : 0);
    text += FormatValues("BestAlternative", state.bestAlternative);

    // Temperature schedule
    text += std::format("InitialTemperature {}\n", state.initialTemperature);
    text += std::format("CurrentTemperature {}\n", state.currentTemperature);
    text += std::format("TemperatureFactor {}\n", state.temperatureFactor);

    // Step distribution matrix, one row on each line
    for (const std::vector<double>& row : state.stepMatrix) { text += FormatValues("StepMatrix", row); }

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
bool ReadStateValue(const std::string& key, std::span<const std::string> values, VsaState& state) {

    // Lines holding a list of values. The sizes are checked once the section is complete.
    std::vector<double>* list = nullptr;
    if (key == "BestAlternative") { list = &state.bestAlternative; }

    // Each row of the step distribution matrix is on its own line, in order
    else if (key == "StepMatrix") { list = &state.stepMatrix.emplace_back(); }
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
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, VsaCheckpoint& checkpoint) {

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
bool ReadBatchValue(const std::string& key, std::span<const std::string> values, std::size_t numberOfParameters, VsaBatch& batch) {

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
bool StateIsComplete(const VsaState& state, std::size_t numberOfParameters) {
    // Every row of the step distribution matrix must also be present
    if (state.stepMatrix.size() != numberOfParameters) { return false; }
    for (const std::vector<double>& row : state.stepMatrix) {
        if (row.size() != numberOfParameters) { return false; }
    }
    return state.bestAlternative.size() == numberOfParameters;
}

} // namespace

/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. All parameters are assigned default values and then the user input file is checked for overriding values. The step distribution
matrix is initialized to the identity matrix.
**************************************************************************************************************************************************************/
VandSA::VandSA() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    char tmp2[DEF_STR_SZ];
    int numberOfParameters = m_pParamGroup->GetNumParams();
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
                else if (strstr(line, "FinalTemperature") != NULL) {
                    // Set the final temperature
                    sscanf(line, "%s %lf", tmp, &m_FinalTemp);
                    m_bUserFinalTemp = true;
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
                else if (strstr(line, "TransitionMethod") != NULL) {
                    // Set the transition method
                    sscanf(line, "%s %s", tmp, tmp2);
                    MyStrLwr(tmp2);
                    if (strcmp(tmp2, "vanderbilt") == 0) { m_TransitionMethod = TRANS_VANDR; }
                    else if (strcmp(tmp2, "gauss") == 0) { m_TransitionMethod = TRANS_GAUSS; }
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

    // Initialize the matrices, with the step distribution matrix set to the identity matrix
    m_Q = std::vector<std::vector<double>>(numberOfParameters, std::vector<double>(numberOfParameters, 0.00));
    m_QT = m_Q;
    m_Cov = m_Q;
    m_Shape = m_Q;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_Q[entryParameter][entryParameter] = 1.00;
    }

    // TODO: port support for the TelescopingStrategy option. Telescoping corrections are applied to each transition by the pre-refactor algorithm,
    // but telescoping has not yet been re-enabled within the Algorithm base class.

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the SA and it's member variables
**************************************************************************************************************************************************************/
void VandSA::Destroy(void) {

    m_Current.clear();
    m_Q.clear();
    m_QT.clear();
    m_Cov.clear();
    m_Shape.clear();

    IncDtorCount();
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets a parameter set into the parameter group so that it is reflected in the log/model state.
**************************************************************************************************************************************************************/
void VandSA::SetParameterGroup(std::vector<double> parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
CorrectParameters()

Applies any user-specified parameter corrections to a parameter set and returns the corrected values.
**************************************************************************************************************************************************************/
std::vector<double> VandSA::CorrectParameters(std::vector<double> parameters) {

    SetParameterGroup(parameters);
    PerformParameterCorrections();

    std::vector<double> corrected;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        corrected.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetEstimatedValueTransformed());
    }

    return corrected;
}

/**************************************************************************************************************************************************************
Initialize()

Evaluates the starting point along with one perturbation (+/-5% of the parameter range) for each additional MPI process, and keeps the best one.
Following the pre-refactor algorithm, each perturbation is applied to the previous perturbation.
**************************************************************************************************************************************************************/
void VandSA::Initialize(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Creates the starting points
    const auto createStartingPoints = [&]() {
        // The starting point is the first parameter set
        std::vector<std::vector<double>> samples;
        samples.push_back(CorrectParameters(m_BestAlternative));

        // Perturb the starting point for each of the remaining processes
        std::vector<double> perturbed = m_BestAlternative;
        for (int entrySample = 1; entrySample < numberOfMpiProcesses; entrySample++) {
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                double lwr = m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed();
                double upr = m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed();

                // Random value from -5% to +5% of the range
                double r = (UniformRandom() - 0.5) * 0.1 * (upr - lwr);
                r += perturbed[entryParameter];

                // Enforce bounds
                if (r > upr) r = upr;
                if (r < lwr) r = lwr;

                perturbed[entryParameter] = r;
            }

            perturbed = CorrectParameters(perturbed);
            samples.push_back(perturbed);
        }
        return samples;
    };

    // Evaluate the starting points
    VsaBatch batch = CreateBatch(createStartingPoints);
    SolveBatch(batch);
    WriteCheckpointResults(batch);

    // The starting point sets the initial best, which is replaced by any improving perturbation
    m_BestObjective = batch.objectives[0];
    m_BestAlternative = batch.samples[0];
    for (std::size_t entrySample = 1; entrySample < batch.samples.size(); entrySample++) {
        if (batch.objectives[entrySample] < m_BestObjective) {
            m_BestObjective = batch.objectives[entrySample];
            m_BestAlternative = batch.samples[entrySample];
        }
    }
    m_bBestSolved = true;
}

/**************************************************************************************************************************************************************
GenerateRandomMove()

Displaces each parameter by a random amount, uniformly distributed within +/-10% of the parameter range. Moves that leave the bounds are replaced by moving
half the distance to the bound.
**************************************************************************************************************************************************************/
void VandSA::GenerateRandomMove(std::vector<double>& parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(entryParameter);
        double upr = pParam->GetUpperBoundTransformed();
        double lwr = pParam->GetLowerBoundTransformed();
        double curVal = parameters[entryParameter];
        double width = (upr - lwr);
        if ((width >= 1.00) && (width < 10.00) && (strcmp(pParam->GetType(), "real") != 0)) width = 10.00;

        // Generate a random displacement
        double r = (((2.00 * ((double)MyRand() / (double)MY_RAND_MAX)) - 1.00) * width) / 10.00;
        double adjVal = curVal + r;

        // If out of bounds, move half the distance
        if (adjVal > upr) { adjVal = (upr + curVal) / 2.00; m_NumUprViols++; }
        if (adjVal < lwr) { adjVal = (curVal + lwr) / 2.00; m_NumLwrViols++; }

        parameters[entryParameter] = adjVal;
    }
}

/**************************************************************************************************************************************************************
Melt()

'Melts' the design space to determine the initial temperature. A random walk is taken from the current best solution, and the initial temperature is
computed as the standard deviation of the objectives along the walk. The steps of the walk are evaluated together.

Steps restored from a checkpoint are not generated or solved again. The walk continues from the last of them if more are needed.
**************************************************************************************************************************************************************/
void VandSA::Melt(void) {

    std::vector<double> melts;                                              // Objectives of the melting trials

    // Random walk starting from the current best solution
    std::vector<double> walk = m_BestAlternative;

    // Generates the next set of steps in the walk
    const auto createSteps = [&]() {
        std::vector<std::vector<double>> samples;
        for (int entrySample = (int)melts.size(); entrySample < m_NumMelts; entrySample++) {
            GenerateRandomMove(walk);
            walk = CorrectParameters(walk);
            samples.push_back(walk);
        }
        return samples;
    };

    while ((int)melts.size() < m_NumMelts) {
        // Generate and evaluate the steps
        VsaBatch batch = CreateBatch(createSteps);
        SolveBatch(batch);
        WriteCheckpointResults(batch);
        walk = batch.samples.back();                                        // The walk continues from the last step
        m_MeltCount += (int)batch.samples.size();

        // Update the best solution, if a new one is found
        for (std::size_t entrySample = 0; entrySample < batch.samples.size(); entrySample++) {
            melts.push_back(batch.objectives[entrySample]);
            if (batch.objectives[entrySample] < m_BestObjective) {
                m_BestObjective = batch.objectives[entrySample];
                m_BestAlternative = batch.samples[entrySample];
            }
        }
    }
    const int numberOfMelts = (int)melts.size();

    // Compute the current convergence value
    double median = CalcMedian(melts.data(), numberOfMelts);
    m_CurStop = CalculateConvergence(median);

    /*---------------------------------------------
    Check the initial temperature against the
    following constraints:
       NEARLY_ZERO <= final temperature <=  1.00
    If these constraints are violated, suggest user
    adjust the 'OuterIterations' parameter.
    ---------------------------------------------*/
    m_CurTemp = m_InitTemp = CalcStdDev(melts.data(), numberOfMelts, CENTRAL_TEND_PCTILE);

    // If user supplied final temp, compute corresponding reduction factor
    if (m_bUserFinalTemp == true) {
        m_TempFactor = pow((m_FinalTemp / m_InitTemp), 1.00 / (double)m_MaxOuter);
    }

    if ((m_TempFactor < 1.00) && (m_TempFactor > 0.00)) {
        double maxTemp = 1.00 / pow(m_TempFactor, (double)m_MaxOuter);
        double minTemp = NEARLY_ZERO * maxTemp;

        if (m_InitTemp < minTemp) {
            LogError(ERR_SA_TEMP, "Final temperature nearly zero, consider reducing OuterIterations");
        }
        if (m_InitTemp > maxTemp) {
            LogError(ERR_SA_TEMP, "Final temperature very high, consider increasing OuterIterations");
        }
    }
    else {
        // User-supplied reduction rate is not valid, compute internally
        LogError(ERR_BAD_ARGS, "Invalid temperature reduction rate; using internally calculated value");
        m_TempFactor = pow((1.00 / m_InitTemp), 1.00 / (double)m_MaxOuter);
    }
}

/**************************************************************************************************************************************************************
VanderbiltTransition()

Generates a move from the current parameter set using equation (5) of the paper: dx = Q*u, where u is uniformly distributed from -sqrt(3) to +sqrt(3).
Moves that leave the bounds are replaced by moving half the distance to the bound.
**************************************************************************************************************************************************************/
std::vector<double> VandSA::VanderbiltTransition(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<double> proposal = m_Current;

    // Randomly initialize the 'u' vector
    std::vector<double> u;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        u.push_back((((double)MyRand() / (double)MY_RAND_MAX) * 2.00 * sqrt(3.00)) - sqrt(3.00));
    }

    // Compute delta x
    std::vector<double> dx(numberOfParameters, 0.00);
    std::vector<double*> Q;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) { Q.push_back(m_Q[entryParameter].data()); }
    VectMult(Q.data(), u.data(), dx.data(), numberOfParameters, numberOfParameters);

    // Make a move
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(entryParameter);
        double upr = pParam->GetUpperBoundTransformed();
        double lwr = pParam->GetLowerBoundTransformed();
        double val = m_Current[entryParameter];
        double adj = val + dx[entryParameter];

        // If out of bounds, move half the distance
        if (adj > upr) { adj = (upr + val) / 2.00; m_NumUprViols++; }
        if (adj < lwr) { adj = (val + lwr) / 2.00; m_NumLwrViols++; }

        proposal[entryParameter] = adj;
    }

    return CorrectParameters(proposal);
}

/**************************************************************************************************************************************************************
GaussTransition()

Generates a move from the current parameter set. Each parameter is perturbed using a normal distribution centered on the current value, with a standard
deviation estimated from the current objective function value (limited to 68% of the parameter range).
**************************************************************************************************************************************************************/
std::vector<double> VandSA::GaussTransition(double currentObjective) {

    int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<double> proposal = m_Current;
    double sd = sqrt(MyMax(NEARLY_ZERO, fabs(currentObjective)) / (double)numberOfParameters);

    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(entryParameter);
        double upr = pParam->GetUpperBoundTransformed();
        double lwr = pParam->GetLowerBoundTransformed();
        double curVal = m_Current[entryParameter];

        // 1 std. dev. should not cover more than 68% of the range
        double range = upr - lwr;
        double sdmax = range * 0.68;
        double sdi = (sd > sdmax) ? sdmax : sd;

        // Epsilon perturbation using normal distribution
        double val = MyGaussRand(curVal, sdi);

        // Enforce parameter limits
        double r = 2 * ((double)MyRand() / (double)MY_RAND_MAX) - 1.00; // -1 to 1
        if ((val > upr) && (r >= 0.00)) val = curVal + (upr - curVal) * r;
        if ((val > upr) && (r < 0.00)) val = curVal + (curVal - lwr) * r;
        if ((val < lwr) && (r >= 0.00)) val = curVal - (curVal - lwr) * r;
        if ((val < lwr) && (r < 0.00)) val = curVal - (upr - curVal) * r;

        proposal[entryParameter] = val;
    }

    return CorrectParameters(proposal);
}

/**************************************************************************************************************************************************************
AcceptTransition()

Tests a solved transition against the acceptance criteria: the move is accepted if it does not increase the objective, or if a uniform random number is less
than the acceptance probability exp(-dE/T). If the decision was already made before a warm start, <restored> holds it and no random number is drawn. Returns
true if the move is accepted.
**************************************************************************************************************************************************************/
bool VandSA::AcceptTransition(double proposalObjective, double currentObjective, std::optional<bool> restored) {

    if (proposalObjective <= currentObjective) {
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
UpdateStepMatrix()

Updates the step distribution matrix (Q) from the parameter sets visited during an equilibration. The average parameter values (eqn 10 of the paper) and
shape matrix (eqn 11) are used to estimate the covariance of the next iteration (eqn 13), which is factored using Cholesky decomposition (eqn 7).
**************************************************************************************************************************************************************/
void VandSA::UpdateStepMatrix(std::vector<std::vector<double>> transitions) {

    int numberOfParameters = m_pParamGroup->GetNumParams();
    const int numberOfTransitions = (int)transitions.size();

    // Average parameter transition (eqn 10 of the paper)
    std::vector<double> A(numberOfParameters, 0.00);
    for (int i = 0; i < numberOfParameters; i++) {
        for (int m = 0; m < numberOfTransitions; m++) {
            A[i] += transitions[m][i];
        }
        A[i] /= (double)numberOfTransitions;
    }

    // Shape estimate (eqn 11 of the paper)
    for (int i = 0; i < numberOfParameters; i++) {
        for (int j = 0; j < numberOfParameters; j++) {
            m_Shape[i][j] = 0.00;
            for (int m = 0; m < numberOfTransitions; m++) {
                m_Shape[i][j] += (transitions[m][i] - A[i]) * (transitions[m][j] - A[j]);
            }
            m_Shape[i][j] /= (double)numberOfTransitions;
        }
    }

    // Estimate the covariance of the next iteration (eqn 13 of the paper)
    for (int i = 0; i < numberOfParameters; i++) {
        for (int j = 0; j < numberOfParameters; j++) {
            m_Cov[i][j] = (3.00 * m_Shape[i][j]) / (0.11 * (double)numberOfTransitions);
        }
    }

    // Compute Q of the next iteration, using Cholesky decomposition (eqn 7 of the paper)
    std::vector<double*> cov, Q, QT;
    for (int i = 0; i < numberOfParameters; i++) {
        cov.push_back(m_Cov[i].data());
        Q.push_back(m_Q[i].data());
        QT.push_back(m_QT[i].data());
    }
    CholeskyDecomp(cov.data(), Q.data(), QT.data(), numberOfParameters);
}

/**************************************************************************************************************************************************************
Equilibrate()

Allows the system to come to equilibrium at the current temperature. This is accomplished by making a number of moves equal to m_MaxInner, starting from the
best solution. Moves are generated in batches from the current location, solved together, and then tested for acceptance in order.
The parameter sets visited are used to update the step distribution matrix.

Batches restored from a checkpoint are not generated or solved again, and keep their accepted moves.
**************************************************************************************************************************************************************/
void VandSA::Equilibrate(void) {

    double currentObjective = m_BestObjective;
    std::vector<double> finner;                                             // Current objective after each transition (used in convergence test)
    std::vector<std::vector<double>> transitions;                           // Current parameter set after each transition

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
            if (m_TransitionMethod == TRANS_VANDR) {
                samples.push_back(VanderbiltTransition());
            }
            else {
                samples.push_back(GaussTransition(currentObjective));
            }
        }
        return samples;
    };

    while ((int)finner.size() < m_MaxInner) {
        // Generate and evaluate a batch of transitions
        VsaBatch batch = CreateBatch(createTransitions);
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
            transitions.push_back(m_Current);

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

    // Compute the current convergence value (eqn 18 of the paper)
    double median = CalcMedian(finner.data(), (int)finner.size());
    m_CurStop = CalculateConvergence(median);

    // Update the step distribution matrix
    UpdateStepMatrix(transitions);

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

Minimize the objective function using Vanderbilt-Louie SA.

The analysis is checkpointed every outer iteration. When warm starting, the previous model solves are loaded into the cache and the analysis resumes from the
most recent checkpoint. The cache is only checked if caching is enabled in the input file; otherwise model solves that were interrupted are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void VandSA::Optimize(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<VsaCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable Vanderbilt-Louie Simulated Annealing checkpoint ({}) was found in {}. Warm start "
                                      "requires a previous analysis run with checkpointing.", CheckpointFilePattern(),
                                      std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();
        m_SolvesAtResume = m_NumSolves;
    }
    else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous Vanderbilt-Louie Simulated Annealing analysis ({}) were found in {}. To resume that analysis, "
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
        if (m_bResumed && m_NumOuter == m_ResumedIteration && m_ResumedStatus < VsaCheckpointStatus::Evaluated) {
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
VsaBatch VandSA::CreateBatch(const std::function<std::vector<std::vector<double>>(void)>& createSamples) {

    // Position of this batch within the current iteration
    const int number = m_NumBatches;
    m_NumBatches++;

    if (number < std::ssize(m_RestoredBatches)) {
        // The parameter sets were created before the interruption, together with any bound violations
        const VsaBatch& restored = m_RestoredBatches[number];
        m_NumUprViols = restored.upperViolations;
        m_NumLwrViols = restored.lowerViolations;
        return restored;
    }

    // Create the parameter sets
    VsaBatch batch;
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
void VandSA::SolveBatch(VsaBatch& batch) {
    if (!batch.finished) {
        batch.objectives.assign(batch.samples.size(), INFINITY);
        ManageSingleObjectiveIterations(batch.samples, 0, m_pParamGroup->GetNumParams(), batch.objectives);
    }
}

/**************************************************************************************************************************************************************
SolveBest()

Solves the best solution at its current location, after a warm start moved it inside new bounds.
**************************************************************************************************************************************************************/
void VandSA::SolveBest(void) {

    // Solve the best solution as a batch of one parameter set
    VsaBatch batch = CreateBatch([this]() { return std::vector<std::vector<double>>{ m_BestAlternative }; });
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
bool VandSA::KeepIterating(void) {
    const bool converged = m_NumOuter > 0 && m_CurStop <= m_StopVal;
    return !converged && m_NumOuter < m_MaxOuter;
}

/**************************************************************************************************************************************************************
RecordIteration()

Sets the best solution into the parameter group and writes the current iteration to the output file. The iteration being finished by a warm start is not
written again if it was already recorded before the interruption.
**************************************************************************************************************************************************************/
void VandSA::RecordIteration(void) {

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
VandSA::LoopState VandSA::StartAnalysis(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Write the information to the primary log file
    WriteSetup2("VandSA", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), numberOfParameters, m_pParamGroup->GetNumTiedParams(), GetNumObservations());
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
  A new TemperatureScaleFactor is still used if neither run has a final temperature.
- If the bounds changed, a best solution outside them is moved inside and solved again, and an analysis that had converged continues. An unfinished iteration
  is only started again if the new bounds exclude one of its parameter sets.
**************************************************************************************************************************************************************/
VandSA::LoopState VandSA::RestoreCheckpoint(VsaCheckpoint checkpoint) {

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
    m_bCheckpointComplete = (checkpoint.status == VsaCheckpointStatus::Complete);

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
    const bool finalTemperatureUsed = checkpoint.settings["FinalTemperature"] != "none" || m_Settings["FinalTemperature"] != "none";
    const bool factorIsValid = inputTempFactor > 0.00 && inputTempFactor < 1.00;

    if (!melted) {
        // The melting operation still has to use the settings of the input file
        m_TempFactor = inputTempFactor;
    }
    else if (changed["TemperatureScaleFactor"] && factorIsValid && !finalTemperatureUsed) {
        // The factor is used directly, so a new one can be used for the rest of the analysis
        m_TempFactor = inputTempFactor;
    }
    else if (changed["TemperatureScaleFactor"] || changed["FinalTemperature"] || changed["NumInitialTrials"]) {
        note("The temperature schedule was already set by iteration 0 and is not changed");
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
        for (const VsaBatch& batch : checkpoint.batches) {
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

Returns true if checkpoint files of a Vanderbilt-Louie Simulated Annealing analysis are in the working directory.
**************************************************************************************************************************************************************/
bool VandSA::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstVsaIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string VandSA::CheckpointFilePattern(void) {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
DescribeSettings()

Describes the settings by their keyword in the input file. A warm start compares them with those saved by the previous run to report changed settings. The
descriptions have no spaces, so that each one is a single value on a checkpoint line.
**************************************************************************************************************************************************************/
std::map<std::string, std::string> VandSA::DescribeSettings(void) {

    // Settings that hold a number
    std::map<std::string, std::string> settings;
    settings["OuterIterations"] = std::format("{}", m_MaxOuter);
    settings["InnerIterations"] = std::format("{}", m_MaxInner);
    settings["NumInitialTrials"] = std::format("{}", m_NumMelts);
    settings["ConvergenceVal"] = std::format("{}", m_StopVal);
    settings["TemperatureScaleFactor"] = std::format("{}", m_TempFactor);

    // The final temperature is optional
    settings["FinalTemperature"] = m_bUserFinalTemp ? std::format("{}", m_FinalTemp) : "none";

    // How transitions are generated
    settings["TransitionMethod"] = (m_TransitionMethod == TRANS_VANDR) ? "vanderbilt" : "gauss";
    return settings;
}

/**************************************************************************************************************************************************************
CurrentState()

Collects the lasting state of the analysis, which is carried from one iteration to the next.
**************************************************************************************************************************************************************/
VsaState VandSA::CurrentState(void) {

    // Best solution
    VsaState state;
    state.bestObjective = m_BestObjective;
    state.bestSolved = m_bBestSolved;
    state.bestAlternative = m_BestAlternative;

    // Temperature schedule
    state.initialTemperature = m_InitTemp;
    state.currentTemperature = m_CurTemp;
    state.temperatureFactor = m_TempFactor;
    state.stepMatrix = m_Q;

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
void VandSA::SetCurrentState(const VsaState& state) {

    // Best solution
    m_BestObjective = state.bestObjective;
    m_bBestSolved = state.bestSolved;
    m_BestAlternative = state.bestAlternative;

    // Temperature schedule
    m_InitTemp = state.initialTemperature;
    m_CurTemp = state.currentTemperature;
    m_TempFactor = state.temperatureFactor;
    m_Q = state.stepMatrix;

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
void VandSA::WriteCheckpointPending(void) {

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
        LogError(ERR_FILE_IO, std::format("Unable to write the Vanderbilt-Louie Simulated Annealing checkpoint {}", CheckpointPath(m_NumOuter).string()).c_str());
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
void VandSA::AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before the next model solve
    std::ofstream file(CheckpointPath(m_NumOuter), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the Vanderbilt-Louie Simulated Annealing checkpoint {}", CheckpointPath(m_NumOuter).string()).c_str());
    }
}

/**************************************************************************************************************************************************************
WriteCheckpointSamples()

Appends the parameter sets of a batch, before they are solved. Batches are numbered from zero in each iteration.
**************************************************************************************************************************************************************/
void VandSA::WriteCheckpointSamples(const VsaBatch& batch) {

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
void VandSA::WriteCheckpointResults(const VsaBatch& batch) {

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
void VandSA::WriteCheckpointEvaluated(void) {

    AppendToCheckpoint("BeginEvaluated\n" + FormatState(CurrentState()) + "EndEvaluated\n");

    // A completion marker has to follow this section to count
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the file of the final iteration, once the solution loop has ended.
**************************************************************************************************************************************************************/
void VandSA::WriteCheckpointComplete(void) {
    AppendToCheckpoint("Complete\n");
    m_bCheckpointComplete = true;
}

/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, or its pending section is incomplete or malformed.

Later sections are only used if they are complete and valid, so a file that was interrupted while one was being written is read at the status of the section
before it. If a section was written again after such an interruption, the last complete one is used.
**************************************************************************************************************************************************************/
std::optional<VsaCheckpoint> VandSA::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file
    enum class Section { None, Pending, Samples, Results, Evaluated };

    // The checkpoint being read, which remembers where it came from
    VsaCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    bool pendingComplete = false;                                       // true once the pending section has been closed
    bool valid = true;                                                  // false if any line of the current section was malformed
    bool complete = false;                                              // true if the completion marker follows the last evaluated section

    // Values of the section being read, kept until the section is known to be complete
    VsaBatch batch;                                                      // Values of a samples or results section
    VsaState evaluated;                                                  // Values of an evaluated section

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
            batch = VsaBatch{};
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
            evaluated = VsaState{};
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
    if (complete) { checkpoint.status = VsaCheckpointStatus::Complete; }
    else if (checkpoint.evaluated) { checkpoint.status = VsaCheckpointStatus::Evaluated; }
    else if (!checkpoint.batches.empty() && checkpoint.batches.front().finished) { checkpoint.status = VsaCheckpointStatus::Solves; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the most recent usable checkpoint. If the file of the most recent iteration is incomplete or unreadable, for example because the analysis was interrupted
while it was being written, the previous iteration is used instead. Returns nothing if no file can be used.
**************************************************************************************************************************************************************/
std::optional<VsaCheckpoint> VandSA::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::sort(files.rbegin(), files.rend());

    // Use the first file that can be read and agrees with its file name
    for (const auto& [iteration, path] : files) {
        std::optional<VsaCheckpoint> checkpoint = ReadCheckpointFile(path);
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
void VandSA::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Max Outer Iterations    : %d\n", m_MaxOuter);
    fprintf(pFile, "Inner Iterations        : %d\n", m_MaxInner);
    fprintf(pFile, "Melting Trials          : %d\n", m_NumMelts);
    fprintf(pFile, "Final Temperature       : ");
    if (m_bUserFinalTemp) { fprintf(pFile, "%E\n", m_FinalTemp); }
    else { fprintf(pFile, "Temperature Reduction Factor of %.2lf\n", m_TempFactor); }
    fprintf(pFile, "Transition Method       : ");
    if (m_TransitionMethod == TRANS_VANDR) { fprintf(pFile, "Vanderbilt-Louie\n"); }
    else { fprintf(pFile, "Gaussian\n"); }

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
void VandSA::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Simulated Annealing (Vanderbilt-Louie Implementation)\n");
    fprintf(pFile, "Desired Convergence Val : %E\n", m_StopVal);
    fprintf(pFile, "Actual Convergence Val  : %E\n", m_CurStop);
    fprintf(pFile, "Max Outer Iterations    : %d\n", m_MaxOuter);
    fprintf(pFile, "Actual Outer Iterations : %d\n", m_NumOuter);
    fprintf(pFile, "Inner Iterations        : %d\n", m_MaxInner);
    fprintf(pFile, "Temperature Reduction   : %.2lf%%\n", m_TempFactor * 100.0);
    fprintf(pFile, "Initial Temperature     : %E\n", m_InitTemp);
    fprintf(pFile, "Final Temperature       : %E\n", m_CurTemp);
    fprintf(pFile, "Initial Pr[Acc]         : %.2lf%%\n", m_InitProb * 100.0);
    fprintf(pFile, "Actual Final Pr[Acc]    : %.2lf%%\n", m_CurProb * 100.0);
    fprintf(pFile, "Expected Final Pr[Acc]  : 50.00%%\n");
    fprintf(pFile, "Melting Evals           : %d\n", m_MeltCount);
    if (m_TransitionMethod == TRANS_VANDR) { fprintf(pFile, "Transition Method       : Vanderbilt-Louie\n"); }
    else { fprintf(pFile, "Transition Method       : Gaussian\n"); }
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
VSA_Program()

Optimize the model using Vanderbilt-Louie SA.
**************************************************************************************************************************************************************/
void VSA_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the Vanderbilt-Louie simulated annealing algorithm
       VandSA *VSA = new VandSA();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       VSA->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
} /* end VSA_Program() */
