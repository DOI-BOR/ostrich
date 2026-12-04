/******************************************************************************
The Levenberg-Marquardt algorithm is a hybrid numerical optimization method 
that initially uses the Steepest-Descent technique. However, since it is 
known that the Steepest-Descent algorithm converges very slowly near the 
optimum point, it is desirable to smoothly transition to a polynomial 
approximation method near the optimum. This implementation of the Levenberg 
algorithm is based upon the description/solution provided in the WinPEST 
user's manual, pages 9-42.

******************************************************************************/

// Include the class header
#include "LevenbergAlgorithm.h"

// Include custom classes
#include "ReadUtility.h"                                                         // ConfigFile, for reading the BeginLevMarAlg block of the input file

// Include C++ classes
#include <algorithm>                                                             // std::ranges::sort, std::clamp
#include <cmath>                                                                 // std::isfinite
#include <cstdio>                                                                // std::FILE, for the shared output writers
#include <format>                                                                // std::format, for writing checkpoints and messages
#include <fstream>                                                               // std::ifstream and std::ofstream, for checkpoint files
#include <span>                                                                  // std::span, for the values on a checkpoint line
#include <string_view>                                                           // std::string_view, for the checkpoint constants
#include <utility>                                                               // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants and helpers

The analysis is checkpointed to one file per iteration, OstGmlIteration_<i>.txt. Values are written in their shortest round-trip form so that a restored
analysis is identical to the analysis that was checkpointed. The shared reading, writing and file handling functions are in ReadUtility, WriteUtility2,
Utility and MathClass.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();          // Objective of an alternative that has not been solved
constexpr int kCheckpointVersion = 1;                                             // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstGmlIteration_";                  // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";                        // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichGmlCheckpoint";           // First keyword of every checkpoint file
constexpr std::string_view kOutputFile = "OstOutput0.txt";                       // Output file of the primary worker

// Path of the checkpoint file of an iteration
std::filesystem::path CheckpointPath(int iteration) {
    return NumberedFilePath(kCheckpointStem, iteration, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
StopWithError()

Reports a problem that prevents the analysis from continuing on the console and in the error log (OstErrors0.txt), then stops the analysis.
**************************************************************************************************************************************************************/
void StopWithError(const std::string& message, ErrorCodeType code) {
    std::cout << message << std::endl;
    LogError(code, message.c_str());
    ExitProgram(1);
}

/**************************************************************************************************************************************************************
ReduceCentralSamples()

For central differences, keeps only the upper sample of each parameter (every second sample) and its objective. The upper samples are then used with the
objectives in the lambda search, in the same way as the single samples of forward and backward differences.
**************************************************************************************************************************************************************/
void ReduceCentralSamples(std::vector<std::vector<double>>& samples, std::vector<double>& objectives) {
    // Keep the upper location as the gradient location
    std::vector<double> objectivesReduced;
    std::vector<std::vector<double>> samplesReduced;

    for (std::size_t entry = 1; entry < samples.size(); entry += 2) {
        objectivesReduced.push_back(objectives[entry]);
        samplesReduced.push_back(samples[entry]);
    }

    objectives = std::move(objectivesReduced);
    samples = std::move(samplesReduced);
}

/**************************************************************************************************************************************************************
ReadSingle()

Reads the single value of a checkpoint line. Returns nothing if there is not exactly one value or it is not a number.
**************************************************************************************************************************************************************/
std::optional<double> ReadSingle(std::span<const std::string> values) {
    return values.size() == 1 ? ParseDouble(values[0]) : std::nullopt;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a settings or state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, GmlCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return !values.empty();
    }

    // The derivative type is written by name
    if (key == "DerivativeType") {
        const std::optional<int> type = values.size() == 1 ? DerivativeTypeFromName(values[0]) : std::nullopt;
        checkpoint.derivativeType = type.value_or(FIRST_FORWARD);
        return type.has_value();
    }

    // The base point flag is yes or no
    if (key == "IncludesBasePoint") {
        checkpoint.includesBasePoint = values.size() == 1 && values[0] == "yes";
        return values.size() == 1 && (values[0] == "yes" || values[0] == "no");
    }

    // Lines holding one value per parameter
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
    const std::optional<double> value = ReadSingle(values);
    if (!value) { return false; }
    const double v = *value;

    // Settings of the analysis
    if (key == "MaximumIterations") { checkpoint.maximumIterations = static_cast<int>(v); }
    else if (key == "ConvergenceTolerance") { checkpoint.convergenceTolerance = v; }
    else if (key == "InitialStepSize") { checkpoint.initialStepSize = v; }
    else if (key == "StepScale") { checkpoint.stepScale = v; }
    else if (key == "StepTolerance") { checkpoint.stepTolerance = v; }
    else if (key == "MinimumLambdas") { checkpoint.minimumLambdas = static_cast<int>(v); }
    else if (key == "NumberOfProcesses") { checkpoint.numberOfProcesses = static_cast<int>(v); }

    // State carried into the iteration
    else if (key == "StepSize") { checkpoint.stepSize = v; }
    else if (key == "ObjectiveTolerance") { checkpoint.objectiveTolerance = v; }
    else if (key == "BestObjective") { checkpoint.bestObjective = v; }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
StatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view StatusName(GmlCheckpointStatus status) {
    switch (status) {
        case GmlCheckpointStatus::Pending: return "pending";
        case GmlCheckpointStatus::Jacobian: return "jacobian";
        case GmlCheckpointStatus::Evaluated: return "evaluated";
        default: return "complete";
    }
}

} // namespace

/******************************************************************************
CTOR()

Initialize data members to reasonable defaults. Certain defaults are then
overridden by the settings of the BeginLevMarAlg block of the input file.
******************************************************************************/
LevenbergAlgorithm::LevenbergAlgorithm() {

    // todo: define each of these values
    /*m_Alpha = 0.00;
    m_Beta = 0.00;
    m_Phi = 1E6;
    m_PhiRatio = 1000.00;
    m_PhiRelRed = 1000.00;
    m_Converge = 1E-4;
    m_RatioConv = 0.30;
    m_RelRedConv = 0.01;
    m_Lambda = 10.00;
    m_LamSF = 1.1;
    m_MaxLambdas = 10;
    m_MaxIter = 30;
    m_MoveLimit = 0.10; //limit parameter moves to 10% of current value
    m_NumMS = 1;*/
    //m_pList = NULL;

    // Define each of these parameters
    //m_NumObs = pObsGroup->GetNumObs();
    //m_NumParams = pParamGroup->GetNumParams();

    /*/NEW_PRINT("double", m_NumParams);
    m_pUpgrade = new double[m_NumParams];

    NEW_PRINT("double", m_NumParams);
    m_pTmpVec = new double[m_NumParams];

    NEW_PRINT("double", m_NumObs);
    m_pGamma = new double[m_NumObs];

    NEW_PRINT("double *", m_NumParams);
    m_pPbyP1 = new double* [m_NumParams];

    NEW_PRINT("double *", m_NumParams);
    m_pPbyP2 = new double* [m_NumParams];

    NEW_PRINT("double *", m_NumParams);
    m_pPbyO1 = new double* [m_NumParams];

    NEW_PRINT("double *", m_NumParams);
    m_pPbyO2 = new double* [m_NumParams];

    NEW_PRINT("double *", m_NumParams);
    m_pScale = new double* [m_NumParams];
    MEM_CHECK(m_pScale);*/

    /*for (i = 0; i < m_NumParams; i++) {
        NEW_PRINT("double", m_NumParams);
        m_pPbyP1[i] = new double[m_NumParams];
    }
    for (i = 0; i < m_NumParams; i++) {
        NEW_PRINT("double", m_NumParams);
        m_pPbyP2[i] = new double[m_NumParams];
    }
    for (i = 0; i < m_NumParams; i++) {
        NEW_PRINT("double", m_NumObs);
        m_pPbyO1[i] = new double[m_NumObs];
    }
    for (i = 0; i < m_NumParams; i++) {
        NEW_PRINT("double", m_NumObs);
        m_pPbyO2[i] = new double[m_NumObs];
    }
    for (i = 0; i < m_NumParams; i++) {
        NEW_PRINT("double", m_NumParams);
        m_pScale[i] = new double[m_NumParams];
    }
    MEM_CHECK(m_pScale[i - 1]);*/

    //fill in non-diagonal scale elements
    /*for (i = 0; i < m_NumParams; i++) {
        for (j = 0; j < m_NumParams; j++) {
            m_pScale[i][j] = 0.00;
        }
    }*/


    //set up statistics class   
    //NEW_PRINT("StatsClass", 1);
    //m_pStats = new StatsClass();
    //MEM_CHECK(m_pStats);
    //RegisterStatsPtr(m_pStats);

    //m_pJacob = NULL;
    //m_pJacobUW = NULL;
    //m_pJacobT = NULL;
    //m_pNormal = NULL;


    // Read the input file into memory
    ConfigFile config(GetInFileName(), "LevenbergAlgorithm::CTOR");

    // Check that the BeginLevMarAlg block is closed, then return to its start. The block is required, so a missing block stops the program.
    config.Find("EndLevMarAlg");
    config.Rewind();
    config.Find("BeginLevMarAlg");

    // Read each line of the block. A setting that cannot be read keeps its default value.
    for (std::string line = config.Next(); !Contains(line, "EndLevMarAlg"); line = config.Next()) {

        if (Contains(line, "ConvergenceTolerance")) {
            // Set the convergence tolerance
            ReadFieldValue(line, 1, m_ObjectiveToleranceMaximum);
        }
        else if (Contains(line, "StepSize")) {
            // Set the initial step size
            ReadFieldValue(line, 1, m_StepSize);
        }
        else if (Contains(line, "StepScale")) {
            // Set the step size adjustment factor
            ReadFieldValue(line, 1, m_StepSizeScaleFactor);
        }
        else if (Contains(line, "MaximumIterations")) {
            // Set the maximum number of iterations
            ReadFieldValue(line, 1, m_NumIterationMaximum);
        }
        else if (Contains(line, "StepTolerance")) {
            // Set the step size tolerance
            ReadFieldValue(line, 1, m_StepToleranceMaximum);
        }
        else if (Contains(line, "MinimumLambdas")) {
            // Set the minimum number of lambdas tried in the lambda search
            ReadFieldValue(line, 1, m_LambdasMinimum);
        }
        else if (Contains(line, "DerivativeType")) {
            // Set the derivative type. An unknown name keeps the default type.
            if (const std::optional<int> derivativeType = DerivativeTypeFromName(Field(line, 1))) { m_DerivativeType = *derivativeType; }
        }
        else {
            // Report a keyword that is not part of the block
            LogError(ERR_FILE_IO, std::format("Unknown token: {}", line).c_str());
        }
    }

    // Keep the step size of the input file. The step size is reduced as the analysis progresses, and a warm start compares the input file with the
    // checkpoint.
    m_InitialStepSize = m_StepSize;

    IncCtorCount();
}/* end CTOR */

/******************************************************************************
Destroy()

Frees up the various matrices and vectors used by the algorithm.
******************************************************************************/
void LevenbergAlgorithm::Destroy(void) {
    //ParameterList* pList, * pNext;
    //int i;

    //delete[] m_pUpgrade;
    //delete[] m_pTmpVec;
    //delete[] m_pGamma;

    //for (i = 0; i < m_NumParams; i++) { delete[] m_pPbyP1[i]; }
    //delete[] m_pPbyP1;

    //for (i = 0; i < m_NumParams; i++) { delete[] m_pPbyP2[i]; }
    //delete[] m_pPbyP2;

    //for (i = 0; i < m_NumParams; i++) { delete[] m_pPbyO1[i]; }
    //delete[] m_pPbyO1;

    //for (i = 0; i < m_NumParams; i++) { delete[] m_pPbyO2[i]; }
    //delete[] m_pPbyO2;

    //for (i = 0; i < m_NumParams; i++) { delete[] m_pScale[i]; }
    //delete[] m_pScale;

    ////free up the model backups used in lambda trials
    //delete m_pNonBkup;
    //delete m_pInitBkup;
    //delete m_pDecBkup;
    //delete m_pIncBkup;
    //delete m_pStats;

    //if (m_pList != NULL) {
    //    pList = m_pList;
    //    while (pList->pNxt != NULL) {
    //        pNext = pList->pNxt; //isolate parameter
    //        pList->pNxt = pNext->pNxt; //unlink paramter
    //        //free up parameter
    //        delete[] pNext->p.v;
    //        delete pNext;
    //    }
    //    //free up head of list
    //    delete[] m_pList->p.v;
    //    delete m_pList;
    //}

    IncDtorCount();
}/* end Destroy() */



/******************************************************************************
WarmStart()

Not used. Warm start is handled by Optimize(), which restores the analysis from
the checkpoint files of a previous run (see RestoreCheckpoints()).
******************************************************************************/
void LevenbergAlgorithm::WarmStart(void) {
}

/******************************************************************************
Optimize()

Perform calibration using either Levenberg-Marquardt or GML-MS.

The analysis is checkpointed every iteration. When warm starting, the checkpoints of every iteration are read, the Jacobian of each finished iteration is
rebuilt, the previous model solves are loaded into the cache, and the analysis resumes from the most recent checkpoint. The cache is only checked if caching
is enabled in the input file; otherwise model solves of an interrupted iteration are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
******************************************************************************/
void LevenbergAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::vector<GmlCheckpoint> checkpoints;

    if (m_bWarmStart) {
        // Read the checkpoints of the previous analysis. The analysis stops if they cannot be used.
        checkpoints = ReadCheckpoints();

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();
        m_SolvesAtResume = m_NumSolves;

    } else if (CheckpointsExist()) {
        // A new analysis would overwrite the checkpoints of a previous analysis, and any it did not overwrite could later be mistaken for this one.
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide.
        StopWithError(std::format("Checkpoint files from a previous Levenberg-Marquardt analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // State of the solution loop
    LoopState state;

    //handle warm start
    if(m_bWarmStart) {
        // Restore the analysis from the checkpoints, reconciling any changes to the input file
        state = RestoreCheckpoints(checkpoints);

    } else {
        // Start a clean analysis
        WriteSetup2("LevenbergAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams());
        WriteStartingMetrics();

        // Get the values out of the parameter group
        std::vector<double> currentValues;

        for (int entry = 0; entry < m_pParamGroup->GetNumParams(); entry++) {
            ParameterABC* temp = m_pParamGroup->GetParamPtr(entry);

            currentValues.push_back(temp->GetEstimatedValueTransformed());
            state.upperValues.push_back(temp->GetUpperBoundTransformed());
            state.lowerValues.push_back(temp->GetLowerBoundTransformed());
        }

        // Initialize the sample
        CalculateJacobianParameters(currentValues, state.lowerValues, state.upperValues, m_StepSize, m_StepToleranceMaximum, m_DerivativeType, state.samples,
                                    state.lockedParameters);

        // Set the initial condition as the last sample, solved with the Jacobian samples, and as the current values
        state.samples.push_back(currentValues);
        state.includesBasePoint = true;

        // Need to set the initial condition as the best best alternative
        m_BestAlternative = currentValues;

        // Toggle the jacobian solve flag to indicate to start with jacobian evaluation
        state.jacobianSolve = true;

        // Checkpoint the samples of the first iteration
        WriteCheckpointPending(state.samples, state.lockedParameters, state.includesBasePoint);
    }

    // Define the initial population to solve
    std::vector<std::vector<double>> samples = std::move(state.samples);
    std::vector<bool> lockedParameters = std::move(state.lockedParameters);

    // Define the initial jacobian
    std::vector<std::vector<double>> jacobian = std::move(state.jacobian);
    std::vector<double> lowerValues = std::move(state.lowerValues);
    std::vector<double> upperValues = std::move(state.upperValues);

    // Create a flag to indicate if in Jacobian or linear search mode
    bool jacobianSolve = state.jacobianSolve;

    // Create a flag to indicate if the base point is the last sample, solved with the Jacobian samples
    bool includesBasePoint = state.includesBasePoint;

    // Enter the solution loop
    std::vector<double> objectivesJacobian = std::move(state.objectivesJacobian);
    bool continueIterations = state.continueIterations;

    while (continueIterations) {

        // Solve for the Jacobian
        if (jacobianSolve) {
            // Initialize the objectives for the solve
            objectivesJacobian = std::vector<double>(samples.size(), INFINITY);

            // Solve the samples
            ManageSingleObjectiveIterations(samples, 0, m_pParamGroup->GetNumParams(), objectivesJacobian);

            // Set the base point as the best. This is the initial condition in iteration zero, or a best solution moved by a warm start.
            if (includesBasePoint) {
                m_BestObjective = objectivesJacobian.back();

                objectivesJacobian.pop_back();
                samples.pop_back();
                includesBasePoint = false;
            }

            // Evaluate for the Jacobian matrix
            CalculateJacobian2(m_BestAlternative, m_BestObjective, objectivesJacobian, samples, m_DerivativeType, lockedParameters, jacobian);

            // Write the gradient information to the checkpoint file
            WriteCheckpointJacobian(samples, objectivesJacobian, lockedParameters, jacobian.back());

            // Handle any adjustements needed to the jacobian samples
            if (m_DerivativeType == FIRST_CENTRAL) {
                ReduceCentralSamples(samples, objectivesJacobian);
            }

            // Toggle the jacobian solve to indicate lambda compute
            jacobianSolve = false;

        }

        // Keep the best output from the gradient for later comparison
        double bestObjectiveGradient;
        int bestObjectiveIndexGradient;

        GetBestSingleObjective(objectivesJacobian, bestObjectiveGradient, bestObjectiveIndexGradient);
        std::vector<double> bestAlternativeGradient = samples[bestObjectiveIndexGradient];


        // Go into a line search for the solution while lambdas produce improvement
        int lambdaCounter = 0;
        double bestLambda;
        int lambdaDirection;
        std::vector<double> objectivesLambda;

        while (!jacobianSolve) {
            // Clear the existing samples
            samples.clear();

            // Create the lambdas
            std::vector<double> lambdas;
            if (lambdaCounter == 0) {
                // Use the initial lamabdas
                lambdas = CreateInitialLambdas();
            } else {
                lambdas = CreateAdditionalLambdas(bestLambda, lambdaDirection);
            }

            for (int entryLambda = 0; entryLambda < lambdas.size(); entryLambda++) {
                // Create a delta vector to hold the parameter correction at the specific delta
                std::vector<double> delta = std::vector<double>(m_pParamGroup->GetNumParams(), 0);

                // Calculate the parameter correction
                for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
                    // Calculate the delta for the parameter
                    if (lockedParameters[entryParameter]) {
                        delta[entryParameter] = m_BestAlternative[entryParameter];
                    } else {
                        double parameterDelta = (jacobian[m_Iteration][entryParameter] * (m_BestObjective - objectivesJacobian[entryParameter])) /
                            (pow(jacobian[m_Iteration][entryParameter], 2) * (1 + lambdas[entryLambda]));

                        // Append into the delta vector
                        delta[entryParameter] += parameterDelta + m_BestAlternative[entryParameter];
                    }
                }

                // Enforce lower parameter bounds
                for (int entry = 0; entry < delta.size(); entry++) {
                    if (delta[entry] < lowerValues[entry]) {
                        delta[entry] = lowerValues[entry];
                    }
                }

                // Enforce upper parameter bounds
                for (int entry = 0; entry < delta.size(); entry++) {
                    if (delta[entry] > upperValues[entry]) {
                        delta[entry] = upperValues[entry];
                    }
                }

                // Push into the sample vector for evalation
                samples.push_back(delta);
            }

            // Evaluate the line search across the deltas
            // Initialize the objectives for the solve
            objectivesLambda = std::vector<double>(samples.size(), INFINITY);

            // Solve the samples
            ManageSingleObjectiveIterations(samples, 0, m_pParamGroup->GetNumParams(), objectivesLambda);

            // Adjust additional lambdas if greater than a single lambda is utilized
            if (lambdas.size() > 1 || m_LambdasMinimum > 1) {
                // Determine if more Lambdas are necessary
                // Find the index of the minimum lambda
                int minLambdaIndex = std::min_element(lambdas.begin() + 1, lambdas.end()) - (lambdas.begin() + 1) + 1;

                // Find the index of the maximum lambda
                int maxLambdaIndex = std::max_element(lambdas.begin() + 1, lambdas.end()) - (lambdas.begin() + 1) + 1;

                // Get the index of the current minimum
                double minimumObjectiveIndex = std::min_element(objectivesLambda.begin(), objectivesLambda.end()) - objectivesLambda.begin();
                int minimumObjectiveValue = *std::min_element(objectivesLambda.begin(), objectivesLambda.end());

                // Set the behavior for the next iteration
                if (*std::min_element(objectivesLambda.begin(), objectivesLambda.end()) > m_BestObjective) {
                    // All solutions are greater than the current best. Break from the lambda loop
                    jacobianSolve = true;
                } else {
                    // Solution has improved. 
                    if (minLambdaIndex == maxLambdaIndex) {
                        // Solution degenerates in the case of 1 element, but the direction has been previously established.
                        // Keep the direction and upate the best lambda value.
                        bestLambda = lambdas[0];

                    } else if (minimumObjectiveIndex == minLambdaIndex && minLambdaIndex != 0) {
                        // Solution is bound by the minimum lambda
                        lambdaDirection = -1;
                        bestLambda = lambdas[minLambdaIndex];

                    } else if (minimumObjectiveIndex == maxLambdaIndex && maxLambdaIndex != 0) {
                        // Solution is bound by the maximum lambda
                        lambdaDirection = 1;                        
                        bestLambda = lambdas[maxLambdaIndex];

                    } else {
                        // Solution is not bound by lambda. Break from the lambda loop.
                        jacobianSolve = true;
                    }
                } 

                // Increment the lambda counter
                lambdaCounter++;

            } else {
                // Direciton has not been established. Transition back to the Jacobian solve.
                jacobianSolve = true;
            }
        }

        // Get the best values from the search
        double bestObjectiveIteration;
        int bestObjectiveIndexIteration;
        
        GetBestSingleObjective(objectivesLambda, bestObjectiveIteration, bestObjectiveIndexIteration);
        std::vector<double> bestAlterativeIteration = samples[bestObjectiveIndexIteration];

        // Compare to the best result from the gradient operation swap, if needed
        if (bestObjectiveGradient < bestObjectiveIteration) {
            bestObjectiveIteration = bestObjectiveGradient;
            bestAlterativeIteration = bestAlternativeGradient;
        }

        // Calculate the tolerance
        m_ObjectiveTolerance = std::abs((bestObjectiveIteration - m_BestObjective) / m_BestObjective);


        // Set the best alternative from the index
        if (bestObjectiveIteration < m_BestObjective) {
            m_BestObjective = bestObjectiveIteration;
            m_BestAlternative = bestAlterativeIteration;
        }

        // Log the iteration
        // Set the values into the pointer groups
        for (int entryParam = 0; entryParam < m_pParamGroup->GetNumParams(); entryParam++) {
            ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParam);
            temp->SetEstimatedValueTransformed(m_BestAlternative[entryParam]);
        }

        // Write iterationr result to the log file, unless a resumed iteration was already recorded before the analysis was interrupted
        if (m_Iteration != m_RecordedIteration) {
            WriteRecord2(m_Iteration, m_BestObjective, m_ObjectiveTolerance, m_pObsGroup, m_pObjFunc, m_pParamGroup);
        }

        // Count the model solves needed to finish an iteration that was interrupted, for the ending metrics
        if (m_bResumed && m_ResumedSolves < 0 && m_Iteration == m_ResumedIteration) {
            m_ResumedSolves = m_NumSolves - m_SolvesAtResume;
        }

        // Increment the generation variable
        m_Iteration++;

        // Determine if the solve should continue
        if (!(m_Iteration < m_NumIterationMaximum && m_StepSize >= m_StepToleranceMaximum)) {
            continueIterations = false;
        }

        // Adjust the step size if necessary
        if (m_ObjectiveTolerance <= m_ObjectiveToleranceMaximum && m_StepSize >= m_StepToleranceMaximum) {
            // Reduce the step size
            m_StepSize /= m_StepSizeScaleFactor;
        }

        // Checkpoint the result of the iteration
        WriteCheckpointEvaluated(m_Iteration - 1);

        // Regenerate the jacobian sample matrix
        if (continueIterations) {
            // Clear the sample vectors
            samples.clear();

            // Clear the objective vectors
            lockedParameters.clear();
            objectivesJacobian.clear();
            objectivesLambda.clear();

            // Update the samples for the new jacobian location
            CalculateJacobianParameters(m_BestAlternative, lowerValues, upperValues, m_StepSize, m_StepToleranceMaximum, m_DerivativeType, samples, lockedParameters);

            // Checkpoint the samples of the next iteration
            WriteCheckpointPending(samples, lockedParameters, false);

            // Toggle the Jacobian solve to true to continue normal solve proceedures
            jacobianSolve = true;
        }
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete && m_Iteration > 0) {
        WriteCheckpointComplete(m_Iteration - 1);
    }

    // Terminate the secondary workers and let the clean up.
    TerminateWorkers();

    //write algorithm metrics
    WriteEndingMetrics();
}

/*
Create the initial lambdas
*/
std::vector<double> LevenbergAlgorithm::CreateInitialLambdas() {
    // Calculate the lambdas based on the number of compute slots
    int numberOfLambdas;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfLambdas);

    if (!m_bSolveOnPrimary) {
        numberOfLambdas--;
    }

    // Override the compute slots with the mimimum number, if greater than the sltos
    if (numberOfLambdas < m_LambdasMinimum) {
        numberOfLambdas = m_LambdasMinimum;
    }

    std::vector<double> lambdas = { 0, 0 };
    int counter = 1;
    while (lambdas.size() < numberOfLambdas) {
        // Append the positive version of the counter into the vector
        lambdas.push_back(counter);

        // Append the negative version of the coutner into the vector
        lambdas.push_back(-counter);

        // Increment the counter
        counter++;
    }

    // Adjust the size of the lambdas to handle the one overage that may result from above
    while (lambdas.size() > numberOfLambdas) {
        lambdas.pop_back();
    }

    // Apply powers of two to the lambdas
    for (int entryLambda = 1; entryLambda < lambdas.size(); entryLambda++) {
        lambdas[entryLambda] = pow(2, lambdas[entryLambda]);
    }
    
    // Return to the calling functions
    return lambdas;
}


/*
Create the supplemental lambdas
*/
std::vector<double> LevenbergAlgorithm::CreateAdditionalLambdas(double lambda, int direction) {

    // Get the factor applied to the current lambda as an initial seed
    int factor = (int)(log(lambda) / log(2));

    // Calculate the number of new lambdas to generate basec on the compute slots
    int numberOfLambdas;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfLambdas);

    if (!m_bSolveOnPrimary) {
        numberOfLambdas--;
    }

    // Make an initial adustment to the factor
    if (direction == -1) {
        factor--;
    } else {
        factor++;
    }

    // Create the additional lambdas
    std::vector<double> lambdas;
    for (int entry = 0; entry < numberOfLambdas; entry++) {
        lambdas.push_back(factor);

        if (direction == -1) {
            factor--;
        } else {
            factor++;
        }
    }

    // Apply powers of two to the lambdas
    for (int entryLambda = 0; entryLambda < lambdas.size(); entryLambda++) {
        lambdas[entryLambda] = pow(2, lambdas[entryLambda]);
    }

    // Return to the calling function
    return lambdas;

}


/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a Levenberg-Marquardt analysis are in the working directory. Static so that the PSO-GML hybrid can check before the
Levenberg-Marquardt phase is created.
**************************************************************************************************************************************************************/
bool LevenbergAlgorithm::CheckpointsExist() {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstGmlIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string LevenbergAlgorithm::CheckpointFilePattern() {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
ParameterNames()

Returns the names of the parameters, in the order used by every parameter vector.
**************************************************************************************************************************************************************/
std::vector<std::string> LevenbergAlgorithm::ParameterNames() {
    std::vector<std::string> names;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        names.emplace_back(m_pParamGroup->GetParamPtr(entryParameter)->GetName());
    }
    return names;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of the current iteration, once its Jacobian samples are created and before they are solved. The file holds:
- The settings of the analysis and the parameters with their bounds, used to reconcile changes to the input file when warm starting.
- The state carried into the iteration: the step size used for the samples, the objective tolerance, and the best solution, which is the base point of the
  samples. The best objective is infinite before the first solve.
- The samples, as a Jacobian record without results. If the base point is solved with the samples (the initial condition in iteration zero), it is the last
  sample and is not part of the record; IncludesBasePoint says so.
The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous iteration is used instead.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointPending(const std::vector<std::vector<double>>& samples, const std::vector<bool>& lockedParameters,
                                                bool includesBasePoint) {

    const std::filesystem::path path = CheckpointPath(m_Iteration);

    // Create the file. A file already present is from an earlier, incomplete attempt at this iteration of the same analysis, since a new analysis does not
    // start while checkpoint files from a previous analysis are present.
    std::ofstream file(path, std::ios::out | std::ios::trunc);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to write the Levenberg-Marquardt checkpoint {}", path.string()).c_str());
        return;
    }

    // Number of MPI processes, which sets the number of lambdas tried in each round of the lambda search
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Identify the file format and the iteration
    file << std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    file << std::format("Iteration {}\n", m_Iteration);
    file << "BeginPending\n";

    // Settings of the analysis, using the keywords of the BeginLevMarAlg block of the input file where there is one
    file << std::format("MaximumIterations {}\n", m_NumIterationMaximum);
    file << std::format("ConvergenceTolerance {}\n", m_ObjectiveToleranceMaximum);
    file << std::format("InitialStepSize {}\n", m_InitialStepSize);              // StepSize of the input file, not the current one
    file << std::format("StepScale {}\n", m_StepSizeScaleFactor);
    file << std::format("StepTolerance {}\n", m_StepToleranceMaximum);
    file << std::format("MinimumLambdas {}\n", m_LambdasMinimum);
    file << std::format("DerivativeType {}\n", DerivativeTypeName(m_DerivativeType));
    file << std::format("NumberOfProcesses {}\n", numberOfMpiProcesses);

    // Parameters and their bounds, in the transformed space used by the samples
    const std::vector<std::string> names = ParameterNames();
    std::vector<double> lowerBounds;
    std::vector<double> upperBounds;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        lowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        upperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }
    file << "Parameters";
    for (const std::string& name : names) { file << ' ' << name; }
    file << '\n';
    file << "LowerBounds " << FormatRoundTrip(lowerBounds) << '\n';
    file << "UpperBounds " << FormatRoundTrip(upperBounds) << '\n';

    // State carried into the iteration
    file << std::format("StepSize {}\n", m_StepSize);
    file << std::format("ObjectiveTolerance {}\n", m_ObjectiveTolerance);
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative " << FormatRoundTrip(m_BestAlternative) << '\n';
    file << "IncludesBasePoint " << (includesBasePoint ? "yes" : "no") << '\n';

    // Samples, without the base point
    const std::vector<std::vector<double>> jacobianSamples(samples.begin(), samples.end() - (includesBasePoint ? 1 : 0));
    WriteJacobianSection(file, MakeJacobianRecord(names, m_BestAlternative, m_BestObjective, m_StepSize, m_DerivativeType, jacobianSamples, lockedParameters),
                         "Samples");

    // Close the section, which marks the file as complete enough to resume from
    file << "EndPending\n";
    file.close();

    // A new iteration has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointJacobian()

Appends the Jacobian of the current iteration to its checkpoint file, once the samples are solved and the Jacobian is calculated. The samples and objectives
are those used by CalculateJacobian2(), without the base point, and the locked flags are those after CalculateJacobian2(). The record ends with EndJacobian;
a record without it is ignored when reading, so the samples are solved again (from the cache, if caching is enabled).
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointJacobian(const std::vector<std::vector<double>>& samples, const std::vector<double>& objectives,
                                                 const std::vector<bool>& lockedParameters, const std::vector<double>& derivatives) {

    const std::filesystem::path path = CheckpointPath(m_Iteration);

    // Append to the file written when the iteration started
    std::ofstream file(path, std::ios::out | std::ios::app);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to update the Levenberg-Marquardt checkpoint {}", path.string()).c_str());
        return;
    }

    // Start on a new line in case an interrupted update left a partial line at the end of the file, then write the record with its results
    file << '\n';
    WriteJacobianSection(file, MakeJacobianRecord(ParameterNames(), m_BestAlternative, m_BestObjective, m_StepSize, m_DerivativeType, samples,
                                                  lockedParameters, objectives, derivatives),
                         "Jacobian");
    file.close();
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the result of an iteration to its checkpoint file, once the lambda search is done, the iteration is recorded and the step size is adjusted: the best
solution, the objective tolerance of the iteration, and the step size for the next iteration. The section ends with EndEvaluated; a section without it is
ignored when reading, so the lambda search is repeated.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointEvaluated(int iteration) {

    const std::filesystem::path path = CheckpointPath(iteration);

    // Append to the file written when the iteration started
    std::ofstream file(path, std::ios::out | std::ios::app);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to update the Levenberg-Marquardt checkpoint {}", path.string()).c_str());
        return;
    }

    // Start on a new line in case an interrupted update left a partial line at the end of the file
    file << "\nBeginEvaluated\n";
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative " << FormatRoundTrip(m_BestAlternative) << '\n';
    file << std::format("ObjectiveTolerance {}\n", m_ObjectiveTolerance);
    file << std::format("StepSize {}\n", m_StepSize);                              // Step size for the next iteration
    file << "EndEvaluated\n";
    file.close();
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final iteration, once the solution loop has ended.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointComplete(int iteration) {

    // Append to the checkpoint of the final iteration
    std::ofstream file(CheckpointPath(iteration), std::ios::out | std::ios::app);

    // Start on a new line in case an interrupted update left a partial line, then mark the analysis as complete
    if (file) {
        file << "\nComplete\n";
        m_bCheckpointComplete = true;
    }
}

/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, or its pending section is incomplete or malformed.

A Jacobian or evaluated section is only used if it is complete and valid, so a file that was interrupted while one was being written is read at the status
of its previous section. If a section was written again after such an interruption, the last complete one is used. An evaluated section only counts after a
Jacobian section, and the completion marker only after an evaluated section.
**************************************************************************************************************************************************************/
std::optional<GmlCheckpoint> LevenbergAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file. The samples are within the pending section.
    enum class Section { None, Pending, Samples, Jacobian, Evaluated };

    // The checkpoint being read, which remembers where it came from
    GmlCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;               // Section the current line belongs to
    bool pendingComplete = false;                  // true once a valid pending section has been closed
    bool pendingValid = true;                      // false if any line of the pending section was malformed
    bool samplesRead = false;                      // true once the samples of the pending section have been read
    std::vector<std::string> block;                // Lines of the samples or Jacobian section being read
    bool evaluatedValid = true;                    // false if any line of the evaluated section being read was malformed
    bool evaluatedComplete = false;                // true once a valid evaluated section follows the Jacobian
    bool complete = false;                         // true if the completion marker follows the last evaluated section

    // Values of the evaluated section being read, kept until the section is known to be complete
    GmlCheckpoint scratch;

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // Lines of the samples and Jacobian sections are kept, and read once the section is closed. Checking this first means a parameter name in the
        // table is never mistaken for a keyword. A new Jacobian section may follow one that was interrupted.
        if ((section == Section::Samples && key != "EndSamples") ||
            (section == Section::Jacobian && key != "EndJacobian" && key != "BeginJacobian")) {
            block.push_back(line);
            continue;
        }

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == kCheckpointHeader) {
            checkpoint.version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Iteration number, which comes before the pending section
        } else if (key == "Iteration" && section == Section::None) {
            const std::optional<int> iteration = values.size() == 1 ? ParseInt(values[0]) : std::nullopt;
            if (!iteration) { return std::nullopt; }
            checkpoint.iteration = *iteration;

        // Pending section markers. The section only counts if every line in it was valid, including the samples.
        } else if (key == "BeginPending") {
            section = Section::Pending;
        } else if (key == "EndPending" && section == Section::Pending) {
            pendingComplete = pendingValid && samplesRead;
            section = Section::None;

        // Samples within the pending section
        } else if (key == "BeginSamples" && section == Section::Pending) {
            block.clear();
            section = Section::Samples;
        } else if (key == "EndSamples" && section == Section::Samples) {
            std::optional<JacobianRecord> samples = ReadJacobianSection(block);
            pendingValid = pendingValid && samples.has_value() && !samples->IsEvaluated();
            if (samples) { checkpoint.samples = std::move(*samples); }
            samplesRead = true;
            section = Section::Pending;

        // Jacobian section. A new section starts from empty, and replaces any earlier one (and the results that followed it) once it is closed.
        } else if (key == "BeginJacobian" && pendingComplete) {
            block.clear();
            section = Section::Jacobian;
        } else if (key == "EndJacobian" && section == Section::Jacobian) {
            std::optional<JacobianRecord> jacobian = ReadJacobianSection(block);
            if (jacobian && jacobian->IsEvaluated()) {
                checkpoint.jacobian = std::move(jacobian);
                evaluatedComplete = false;
                complete = false;
            }
            section = Section::None;

        // Evaluated section markers. Each new section starts from empty, and is only kept once it is closed.
        } else if (key == "BeginEvaluated" && pendingComplete) {
            scratch = GmlCheckpoint{};
            evaluatedValid = true;
            section = Section::Evaluated;
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            // The section counts if every line was valid and it follows a Jacobian section
            if (evaluatedValid && checkpoint.jacobian && !scratch.bestAlternative.empty()) {
                checkpoint.evaluatedBestObjective = scratch.bestObjective;
                checkpoint.evaluatedBestAlternative = std::move(scratch.bestAlternative);
                checkpoint.evaluatedObjectiveTolerance = scratch.objectiveTolerance;
                checkpoint.evaluatedStepSize = scratch.stepSize;
                evaluatedComplete = true;
            }
            complete = false;                                                    // A completion marker must follow this section to count
            section = Section::None;

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete") {
            complete = evaluatedComplete && section == Section::None;

        // Values of the pending section
        } else if (section == Section::Pending) {
            pendingValid = pendingValid && ReadPendingValue(key, values, checkpoint);

        // Values of the evaluated section
        } else if (section == Section::Evaluated) {
            if (key == "BestAlternative") {
                std::optional<std::vector<double>> vector = ParseDoubles(values);
                evaluatedValid = evaluatedValid && vector.has_value();
                if (vector) { scratch.bestAlternative = std::move(*vector); }
            } else {
                const std::optional<double> value = ReadSingle(values);
                evaluatedValid = evaluatedValid && value.has_value();
                if (key == "BestObjective") { scratch.bestObjective = value.value_or(kInfinity); }
                else if (key == "ObjectiveTolerance") { scratch.objectiveTolerance = value.value_or(kInfinity); }
                else if (key == "StepSize") { scratch.stepSize = value.value_or(0.0); }
                else { evaluatedValid = false; }
            }

        // Unexpected content before the pending section is complete means the file is not a usable checkpoint. Afterwards, it is left from an
        // interrupted update and is ignored.
        } else if (!pendingComplete) {
            return std::nullopt;
        }
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || !pendingComplete) { return std::nullopt; }

    // Every vector must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    const auto sized = [numberOfParameters](const auto& vector) { return vector.size() == numberOfParameters; };
    const auto recordConsistent = [&](const JacobianRecord& record) {
        return record.parameterNames == checkpoint.parameterNames && sized(record.basePoint) && sized(record.perturbed);
    };
    const bool consistent =
        numberOfParameters > 0 && sized(checkpoint.lowerBounds) && sized(checkpoint.upperBounds) && sized(checkpoint.bestAlternative) &&
        recordConsistent(checkpoint.samples) &&
        (!checkpoint.jacobian || recordConsistent(*checkpoint.jacobian)) &&
        (!evaluatedComplete || sized(checkpoint.evaluatedBestAlternative));
    if (!consistent) { return std::nullopt; }

    // Status of the file, given by its last complete section
    if (complete) { checkpoint.status = GmlCheckpointStatus::Complete; }
    else if (evaluatedComplete) { checkpoint.status = GmlCheckpointStatus::Evaluated; }
    else if (checkpoint.jacobian) { checkpoint.status = GmlCheckpointStatus::Jacobian; }
    else { checkpoint.status = GmlCheckpointStatus::Pending; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadCheckpoints()

Reads the checkpoints of a previous analysis, from iteration zero up to the most recent usable checkpoint. If the file of the most recent iteration is
incomplete or unreadable, for example because the analysis was interrupted while it was being written, the previous iteration is used instead. Every earlier
iteration must have a finished checkpoint, since the Jacobian of each iteration is rebuilt from them. The analysis stops with an error if no usable
checkpoint is found or an earlier iteration is missing.
**************************************************************************************************************************************************************/
std::vector<GmlCheckpoint> LevenbergAlgorithm::ReadCheckpoints() {

    // Find the checkpoint files and order them by iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, {}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    std::optional<GmlCheckpoint> latest;
    for (auto it = files.rbegin(); it != files.rend() && !latest; ++it) {
        std::optional<GmlCheckpoint> checkpoint = ReadCheckpointFile(it->second);
        if (checkpoint && checkpoint->iteration == it->first) {
            latest = std::move(checkpoint);
        } else {
            // Report the skipped file so the user knows which iteration was used
            std::cout << std::format("Warm start: skipping incomplete checkpoint {}", it->second.filename().string()) << std::endl;
        }
    }

    // Warm start cannot continue without a checkpoint
    if (!latest) {
        StopWithError(std::format("Warm start requested, but no Levenberg-Marquardt checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                  "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Read every earlier iteration, which must be finished
    std::vector<GmlCheckpoint> checkpoints;
    for (int iteration = 0; iteration < latest->iteration; iteration++) {
        // Find the file of the iteration
        const auto match = std::ranges::find(files, iteration, &std::pair<int, std::filesystem::path>::first);
        std::optional<GmlCheckpoint> checkpoint = (match == files.end()) ? std::nullopt : ReadCheckpointFile(match->second);

        // The iteration must have been finished for its Jacobian and result to be used
        if (!checkpoint || checkpoint->iteration != iteration || checkpoint->status < GmlCheckpointStatus::Evaluated) {
            StopWithError(std::format("Warm start: the Levenberg-Marquardt checkpoint of iteration {} ({}) is missing or incomplete, so the analysis cannot "
                                      "be resumed from iteration {}.", iteration, CheckpointPath(iteration).filename().string(), latest->iteration),
                          ERR_FILE_IO);
        }
        checkpoints.push_back(std::move(*checkpoint));
    }

    // The most recent iteration comes last
    checkpoints.push_back(std::move(*latest));
    return checkpoints;
}

/**************************************************************************************************************************************************************
RestoreCheckpoints()

Restores the analysis from the checkpoints of every iteration, and returns the state of the solution loop. The Jacobian of each finished iteration is
rebuilt, so that the Jacobian array matches an analysis that was not interrupted. The analysis then resumes from the last complete section of the most
recent checkpoint:
- Pending:   the samples are solved (from the cache, if caching is enabled).
- Jacobian:  the Jacobian is restored, and the lambda search is started.
- Evaluated: the samples of the next iteration are created, if the analysis continues under the current settings.
- Complete:  as for Evaluated. No further model solves are made unless MaximumIterations was raised or StepTolerance lowered.

The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are reconciled and reported:
- Settings take their values from the current input file, except the step size, which continues from the checkpoint.
- If the bounds changed, the best solution is moved inside the new bounds. A moved best solution is solved again with the next samples.
- If the bounds or the derivative type changed, the samples of an unfinished iteration are created again (and its Jacobian, if any, is discarded).
**************************************************************************************************************************************************************/
LevenbergAlgorithm::LoopState LevenbergAlgorithm::RestoreCheckpoints(const std::vector<GmlCheckpoint>& checkpoints) {

    const GmlCheckpoint& latest = checkpoints.back();
    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} ({})", latest.file.filename().string(), StatusName(latest.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, in every checkpoint for the vectors to have the same meaning
    const std::vector<std::string> names = ParameterNames();
    for (const GmlCheckpoint& checkpoint : checkpoints) {
        if (checkpoint.parameterNames != names) {
            StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                      "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
        }
    }

    // Bounds of the current setup
    LoopState state;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        state.lowerValues.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        state.upperValues.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (latest.maximumIterations != m_NumIterationMaximum) {
        note(std::format("MaximumIterations changed from {} to {}", latest.maximumIterations, m_NumIterationMaximum));
    }
    if (latest.convergenceTolerance != m_ObjectiveToleranceMaximum) {
        note(std::format("ConvergenceTolerance changed from {} to {}", latest.convergenceTolerance, m_ObjectiveToleranceMaximum));
    }
    if (latest.stepScale != m_StepSizeScaleFactor) {
        note(std::format("StepScale changed from {} to {}", latest.stepScale, m_StepSizeScaleFactor));
    }
    if (latest.stepTolerance != m_StepToleranceMaximum) {
        note(std::format("StepTolerance changed from {} to {}", latest.stepTolerance, m_StepToleranceMaximum));
    }
    if (latest.minimumLambdas != m_LambdasMinimum) {
        note(std::format("MinimumLambdas changed from {} to {}", latest.minimumLambdas, m_LambdasMinimum));
    }

    // The step size is reduced as the analysis progresses, so it continues from the checkpoint
    if (latest.initialStepSize != m_InitialStepSize) {
        note(std::format("StepSize changed from {} to {}. The analysis continues with the step size of the checkpoint", latest.initialStepSize,
                         m_InitialStepSize));
    }

    // The number of processes sets the lambdas tried in each round of the lambda search
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
    if (latest.numberOfProcesses != numberOfMpiProcesses) {
        note(std::format("The number of processes changed from {} to {}, which changes the lambdas tried in the lambda search", latest.numberOfProcesses,
                         numberOfMpiProcesses));
    }

    // The derivative type and the bounds decide the samples
    const bool derivativeChanged = latest.derivativeType != m_DerivativeType;
    if (derivativeChanged) {
        note(std::format("DerivativeType changed from {} to {}", DerivativeTypeName(latest.derivativeType), DerivativeTypeName(m_DerivativeType)));
    }
    const bool boundsChanged = latest.lowerBounds != state.lowerValues || latest.upperBounds != state.upperValues;
    if (boundsChanged) {
        note("Parameter bounds changed");
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Jacobian of each finished iteration
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Every iteration before the most recent one is finished. The most recent one is added below if it is finished; an unfinished one adds its Jacobian
    // when it is restored or solved.
    for (std::size_t entry = 0; entry + 1 < checkpoints.size(); entry++) {
        state.jacobian.push_back(checkpoints[entry].jacobian->derivatives);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the most recent iteration
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool finished = latest.status == GmlCheckpointStatus::Evaluated || latest.status == GmlCheckpointStatus::Complete;
    m_Iteration = latest.iteration;
    if (finished) {
        state.jacobian.push_back(latest.jacobian->derivatives);
    }

    // A completed analysis stays marked as complete unless a new iteration is started (WriteCheckpointPending() clears the flag)
    m_bCheckpointComplete = (latest.status == GmlCheckpointStatus::Complete);

    if (finished) {
        // Results of the iteration
        m_BestObjective = latest.evaluatedBestObjective;
        m_BestAlternative = latest.evaluatedBestAlternative;
        m_ObjectiveTolerance = latest.evaluatedObjectiveTolerance;
        m_StepSize = latest.evaluatedStepSize;
    } else {
        // State carried into the iteration. Once the Jacobian is calculated, its base objective includes the solve of the base point in iteration zero.
        m_StepSize = latest.stepSize;
        m_ObjectiveTolerance = latest.objectiveTolerance;
        m_BestObjective = latest.jacobian ? latest.jacobian->baseObjective : latest.bestObjective;
        m_BestAlternative = latest.bestAlternative;
    }

    // Move the best solution inside the current bounds. A moved solution has not been solved, so it is solved with the next samples.
    bool moved = false;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        const double value = std::clamp(m_BestAlternative[entryParameter], state.lowerValues[entryParameter], state.upperValues[entryParameter]);
        moved = moved || value != m_BestAlternative[entryParameter];
        m_BestAlternative[entryParameter] = value;
    }
    if (moved) {
        note("The best solution was outside the new parameter bounds and was moved inside them. It is solved again with the next Jacobian samples");
    }

    // Set the best solution into the parameter group, which is used when the analysis is recorded and reported
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(m_BestAlternative[entryParameter]);
    }

    // Creates the samples of the current iteration at the best solution, and checkpoints them. The base point is solved with the samples if it has not been
    // solved at its current location.
    const auto createSamples = [&](bool includesBasePoint) {
        state.samples.clear();
        state.lockedParameters.clear();
        CalculateJacobianParameters(m_BestAlternative, state.lowerValues, state.upperValues, m_StepSize, m_StepToleranceMaximum, m_DerivativeType,
                                    state.samples, state.lockedParameters);
        state.includesBasePoint = includesBasePoint;
        if (includesBasePoint) {
            // The objective of the base point is not known until it is solved, as at the start of the analysis
            m_BestObjective = kInfinity;
            state.samples.push_back(m_BestAlternative);
        }
        state.jacobianSolve = true;
        WriteCheckpointPending(state.samples, state.lockedParameters, state.includesBasePoint);
    };

    if (!finished && (boundsChanged || derivativeChanged)) {
        // The samples of the unfinished iteration no longer match the setup, so create them again
        note(std::format("The Jacobian samples of iteration {} were created again for the new setup", m_Iteration));
        createSamples(moved || !std::isfinite(m_BestObjective));

    } else if (latest.status == GmlCheckpointStatus::Jacobian) {
        // Restore the Jacobian of the iteration and go straight to the lambda search
        state.samples = JacobianSampleLocations(*latest.jacobian);
        state.objectivesJacobian = JacobianSampleObjectives(*latest.jacobian);
        state.lockedParameters = latest.jacobian->locked;
        state.jacobian.push_back(latest.jacobian->derivatives);
        if (m_DerivativeType == FIRST_CENTRAL) {
            ReduceCentralSamples(state.samples, state.objectivesJacobian);
        }
        state.jacobianSolve = false;

    } else if (latest.status == GmlCheckpointStatus::Pending) {
        // Restore the samples of the iteration, to be solved
        state.samples = JacobianSampleLocations(latest.samples);
        state.lockedParameters = latest.samples.locked;
        state.includesBasePoint = latest.includesBasePoint;
        if (state.includesBasePoint) {
            state.samples.push_back(m_BestAlternative);
        }
        state.jacobianSolve = true;

    } else {
        // The iteration is finished. Continue with the next one if the current settings allow it, using the same test as the solution loop (which uses the
        // step size of the finished iteration).
        m_Iteration = latest.iteration + 1;
        state.continueIterations = m_Iteration < m_NumIterationMaximum && latest.stepSize >= m_StepToleranceMaximum;
        if (state.continueIterations) {
            createSamples(moved);
        }
    }

    // An unfinished iteration may have been recorded before the analysis was interrupted
    if (!finished && IsIterationRecorded(m_Iteration)) {
        m_RecordedIteration = m_Iteration;
    }

    // Remember how the analysis resumed, for the ending metrics
    m_bResumed = true;
    m_ResumedIteration = latest.iteration;
    m_ResumedStatus = latest.status;

    // Return the state of the solution loop to the calling function
    return state;
}



/******************************************************************************
CopyPoint()

Copy data from one point to another.
******************************************************************************/
/*void LevenbergAlgorithm::CopyPoint(MyPoint* from, MyPoint* to, int np) {
   int i;

   for(i = 0; i < np; i++)
   {
      to->v[i] = from->v[i];
   }
}*//* end CopyPoint() */

/******************************************************************************
GetMinDist()

Compute minimum distance from prospective point to previously evaluated
points.
******************************************************************************/
//double LevenbergAlgorithm::GetMinDist(MyPoint * Point, ParameterList * List)
//{
//   ParameterList * pCur;
//   int i, np;
//   double d, dmin;
//   double v1, v2;
//
//   dmin = NEARLY_HUGE;
//   np = m_pModel->GetParamGroupPtr()->GetNumParams();
//
//   for(pCur = List; pCur != NULL; pCur = pCur->pNxt)
//   {
//      d = 0.00;
//      for(i = 0; i < np; i++)
//      {
//         v1 = Point->v[i];
//         v2 = pCur->p.v[i];
//         d += (v1-v2)*(v1-v2);
//      }/* end for() */
//      d = sqrt(d);
//
//      if(d < dmin) dmin = d;
//   }/* end for() */   
//
//   return dmin;
//}/* end GetMinDist() */

/******************************************************************************
GetRndParamSet()

Generate a random parameter set.
******************************************************************************/
/*void LevenbergAlgorithm::GetRndParamSet(MyPoint * Point)
{
   int i, np;
   double lwr, upr, range, r;

   np = m_pModel->GetParamGroupPtr()->GetNumParams();

   for(i = 0; i < np; i++)
   {
      lwr = m_pModel->GetParamGroupPtr()->GetParamPtr(i)->GetLowerBoundTransformed();
      upr = m_pModel->GetParamGroupPtr()->GetParamPtr(i)->GetUpperBoundTransformed();
      range = upr - lwr;
      r = (double)MyRand() / (double)MY_RAND_MAX;
      Point->v[i] = (r * range) + lwr;
   }
}*//* end GetRndParamSet() */

/******************************************************************************
CalibrateGML()

Perform calibration using Levenberg-Marquardt, equivalent to one application
of GML-MS.
******************************************************************************/
//void LevenbergAlgorithm::CalibrateGML(void)
//{
//   static int GMLcount = 0;
//   StatusStruct pStatus;
//   double oldPhi;
//   double * pMinJac;
//   int done;
//   int id;
//   
//   MPI_Comm_rank(MPI_COMM_WORLD, &id);
//
//   m_CurIter = 0;
//
//   //write banner
//   WriteBanner(m_pModel, "iter  obj. function  ", "lambda");
//
//   m_Phi = m_pModel->Execute();
//   m_pModel->SaveBest(0); //save the input and output files of the best configuration
//   m_BestSavedPhi = m_Phi;
//   InsertParamSet();
//   m_NumEvals++;
// 
//   //write iteration data
//   WriteRecord(m_pModel, 0, m_Phi, m_Lambda);
//   pStatus.curIter = 0;
//   pStatus.maxIter = m_MaxIter;
//   pStatus.pct = (((float)100.00*(float)GMLcount)/(float)m_NumMS);
//   pStatus.numRuns = m_pModel->GetCounter();
//   WriteStatus(&pStatus);
//
//   //main loop, iterates using Levenberg-Marquardt alg.
//   done = 0;
//   while(done == 0)
//   {
//      if(IsQuit() == true)
//      { 
//         done = 1;
//         MPI_Bcast(&done, 1, MPI_INTEGER, 0, MPI_COMM_WORLD);
//         break;
//      }
//
//      m_CurIter++;
//
//      /* ----------------------------------------------------
//      Calculate the Jacobian matrix, possibly in parallel.
//      ------------------------------------------------------ */
//      CalcJacobian();
//      pMinJac = m_pStats->GetMinJac();
//
//      if(id == 0)
//      {
//         CalcNormal(); //calculate the normal matrix
//         CalcScale(); //calculate the scale matrix
//         //determine best lambda for current iteration
//         oldPhi = m_Phi;
//         AdjustLambda();
//
//         //check move against the best Jacobian evaluation
//         if(pMinJac[0] < m_Phi)
//         {
//            m_Phi = pMinJac[0];
//            //use the min Jacobian data to adjust model and parameter and observation groups
//            m_pModel->SetObjFuncVal(pMinJac[0]);
//            m_pModel->GetParamGroupPtr()->WriteParams(&(pMinJac[1]));
//            m_pModel->GetObsGroupPtr()->WriteObservations(&(pMinJac[1+m_NumParams]));
//         }/* end if() */
//            
//         //check for convergence
//         m_PhiRatio = m_Phi / oldPhi;
//         m_PhiRelRed = fabs(1.00 - m_PhiRatio);
//
//         //write iteration data
//         WriteRecord(m_pModel, m_CurIter, m_Phi, m_Lambda);
//         pStatus.curIter = m_CurIter;
//         pStatus.pct = (((float)100.00*(float)GMLcount)/(float)m_NumMS) + 
//                       (((float)100.00*(float)m_CurIter)/((float)m_MaxIter*(float)m_NumMS));
//         pStatus.numRuns = m_pModel->GetCounter();
//         WriteStatus(&pStatus);
//
//         if ((m_CurIter >= m_MaxIter) ||
//            (m_PhiRelRed < m_Converge) ||
//            ((oldPhi - m_Phi) < m_Converge))
//         {
//            done = 1;
//            pStatus.pct = (((float)100.00*(float)GMLcount+1)/(float)m_NumMS);
//         }/* end if() */
//      }/* end if(master processor) */
//      MPI_Bcast(&done, 1, MPI_INTEGER, 0, MPI_COMM_WORLD);
//
//      //perform intermediate bookkeeping
//      m_pModel->Bookkeep(false);
//   }/* end while() */
//   m_NumIters = m_CurIter;
//   GMLcount++;
//}/* end CalibrateGML() */

/******************************************************************************
CalcJacobian()

Calculate the Jacobian matrix (matrix of dObs/dParams) using the algorithm
in the Statistics Class.
******************************************************************************/
/*void LevenbergAlgorithm::CalcJacobian(void)
{
   m_pJacob   = m_pStats->CalcJacobian(&m_BestSavedPhi);
   m_pJacobT  = m_pStats->GetJacobT();
   m_pJacobUW = m_pStats->GetJacobUW();
   m_pStats->AdjustJacobian();
}*//* end CalcJacobian() */

/******************************************************************************
CalcNormal()

Calculate what is known as the 'normal' regression matrix:
   (J^T)*Q*J.
******************************************************************************/
/*void LevenbergAlgorithm::CalcNormal(void)
{   
   m_pNormal = m_pStats->CalcNormal();
}*//* end CalcNormal() */

/******************************************************************************
CalcScale()

Calculate the scaling matrix. It is an all diagonal matrix that scales the
'normal' matrix so as to avoid numerical round-off errors and instability 
problems.
******************************************************************************/
//void LevenbergAlgorithm::CalcScale(void)
//{
//   int i, p;   
//
//   p = m_NumParams - m_pStats->GetNumHeldParams();
//   for(i = 0; i < p; i++)
//   {
//      m_pScale[i][i] = (1.00 / sqrt(m_pNormal[i][i]));
//   }/* end for() */  
//}/* end CalcScale() */

/******************************************************************************
AdjustLambda()

Modify lambda in various ways to determine the best lambda for the current 
iteration. Reducing lambda is favored, but increasing lambda and leaving lambda
at its current value are also tested.
******************************************************************************/
//void LevenbergAlgorithm::AdjustLambda(void)
//{   
//   int iter;
//   double oldPhi, phiConst, phiDec, phiInc, phiTry;
//   double lamConst, lamDec, lamInc, lamTry;   
//      
//   lamConst = m_Lambda;
//   lamDec   = m_Lambda / m_LamSF;
//   lamInc   = m_Lambda * m_LamSF;
//
//   //display banner
//   WriteInnerEval(WRITE_LEV, m_MaxLambdas, '.');
//   
//   //Compute initial lambda effects
//   WriteInnerEval(1, m_MaxLambdas, '.');
//   m_pInitBkup->Store();
//   phiConst =  TryLambda(lamConst); //non-adjusted lambda trial
//   m_pNonBkup->Store();
//
//   WriteInnerEval(2, m_MaxLambdas, '-');
//   m_pInitBkup->SemiRestore();
//   phiDec = TryLambda(lamDec); //decreased lambda trial
//   m_pDecBkup->Store(); 
//
//   WriteInnerEval(3, m_MaxLambdas, '+');
//   m_pInitBkup->SemiRestore();
//   phiInc = TryLambda(lamInc); //increased lambda trial
//   m_pIncBkup->Store();
//   m_pInitBkup->SemiRestore();
//
//   iter = 3;
//
//   //check to see if none of the lambda adjustments were effective
//   if((m_Phi < phiConst) && (m_Phi < phiDec) && (m_Phi < phiInc))
//   {
//      m_Lambda /= m_LamSF;
//      WriteInnerEval(WRITE_ENDED, m_MaxLambdas, 'n');
//      return;
//   }/* end if() */
//
//   /*------------------------------------------------
//   Decreasing lambda caused obj. func. to decrease...
//   and more so than a constant or increasing lambda
//   ------------------------------------------------*/
//   if((phiDec < m_Phi) && (phiDec <= phiInc) && (phiDec <= phiConst))
//   {         
//      oldPhi = m_Phi;
//      m_pDecBkup->SemiRestore();
//      while(iter < m_MaxLambdas)
//      {
//         //converged?
//         m_PhiRatio = phiDec / oldPhi;
//         m_PhiRelRed = 1.00 - m_PhiRatio;
//         if((m_PhiRatio < m_RatioConv) || 
//            ((m_PhiRelRed < m_RelRedConv) && (m_PhiRelRed > 0.00)))
//         {
//            //update phi, lambda
//			m_pDecBkup->SemiRestore();
//            m_Phi = phiDec;
//            m_Lambda = lamDec;
//            WriteInnerEval(WRITE_ENDED, m_MaxLambdas, 'c');
//            return;
//         }/* end if() */
//
//         //try decreasing lambda
//         WriteInnerEval(iter+1, m_MaxLambdas, '-');
//         lamTry = lamDec / m_LamSF;
//         oldPhi = phiDec;
//         phiTry = TryLambda(lamTry);
//         
//         if(phiTry < oldPhi) //obj. reduced, accept trial move
//         {   
//            phiDec = phiTry;
//            lamDec = lamTry;            
//            m_pDecBkup->Store();            
//         }/* end if() */
//         else { break;} //failed to reduce, reject move and exit loop.
//         iter++;         
//      }/* end while */      
//   }/* end if() */
//
//   /*------------------------------------------------
//   Increasing lambda caused obj. func. to decrease...
//   and more so than a constant or decreasing lambda
//   ------------------------------------------------*/
//   if((phiInc < m_Phi) && (phiInc <= phiDec) && (phiInc <= phiConst))
//   {         
//      oldPhi = m_Phi;
//      m_pIncBkup->SemiRestore();
//      while(iter < m_MaxLambdas)
//      {
//         //converged?
//         m_PhiRatio = phiInc / oldPhi;
//         m_PhiRelRed = 1.00 - m_PhiRatio;
//         if((m_PhiRatio < m_RatioConv) || 
//            ((m_PhiRelRed < m_RelRedConv) && (m_PhiRelRed > 0.00)))
//         {
//            //update phi, lambda            
//			m_pIncBkup->SemiRestore();
//            m_Phi = phiInc;
//            m_Lambda = lamInc;
//            WriteInnerEval(WRITE_ENDED, m_MaxLambdas, 'c');
//            return;
//         }/* end if() */
//
//         //try increasing lambda
//         WriteInnerEval(iter+1, m_MaxLambdas, '+');
//         lamTry = lamInc * m_LamSF;
//         oldPhi = phiInc;
//         phiTry = TryLambda(lamTry);
//         
//         if(phiTry < oldPhi) //obj. reduced, accept trial move
//         {
//            phiInc = phiTry;
//            lamInc = lamTry;            
//            m_pIncBkup->Store();            
//         }/* end if() */
//         else { break;}//failed to reduce, reject move and exit loop.
//         iter++;         
//      }/* end while */      
//   }/* end if() */
//
//   /*
//   Didn't converge on a lambda, but some lambda(s) did reduce obj. func.
//   Use the lambda that had the best result.
//   */
//   if((phiDec <= phiConst) && (phiDec <= phiInc))
//   {     
//      m_pDecBkup->SemiRestore();
//      m_Phi = phiDec;
//      m_Lambda = lamDec;
//   }/* end if() */
//   else if((phiConst <= phiDec) && (phiConst <= phiInc))
//   {      
//      m_pNonBkup->SemiRestore();
//      m_Phi = phiConst;
//      m_Lambda = lamConst;
//   }/* end else if() */
//   else
//   {    
//      m_pIncBkup->SemiRestore();
//      m_Phi = phiInc;
//      m_Lambda = lamInc;
//   }/* end else() */
//
//   WriteInnerEval(WRITE_ENDED, m_MaxLambdas, 'y');
//}/* end AdjustLambda() */

/******************************************************************************
TryLambda()

Using the lambda argument, compute alpha (the Marquardt parameter) and the 
associated upgrade vector. Then apply this upgrade vector to the current set
of model parameters and execute the model.

Returns: The value of the obj. function, as returned by the Model class.
******************************************************************************/
//double LevenbergAlgorithm::TryLambda(double lambda)
//{
//   double phi;
//
//   //fill in vector of residuals [needed by CalcUpgrade() and CalcBeta()]
//   m_pResid = m_pStats->CalcResiduals();
//   m_pStats->AdjustResiduals();
//
//   //solve for alpha (Marquardt parameter)
//   CalcAlpha(lambda);
//   //calculate the upgrade vector (the optimal direction)
//   CalcUpgrade();
//   //calculate the gamma vector (used in beta calculation)
//   CalcGamma();
//   /* Calculate beta, a factor that scales the upgrade vector 
//   to achieve optimal step size */
//   CalcBeta();
//   //Update model parameters using beta and upgrade vector
//   AdjModelParams();
//   //Evaluate objective function at revised location
//   phi = m_pModel->Execute();
//   if(phi < m_BestSavedPhi)
//   {
//      m_pModel->SaveBest(0);
//      m_BestSavedPhi = phi;
//   }
//   InsertParamSet();
//   m_NumEvals++;
//   return phi;
//}/* end TryLambda() */

/******************************************************************************
CalcAlpha()

Compute alpha, the Marquardt parameter, based on the given lambda value. 
By definition, alpha = lambda/max(Si), where max(Si) is the maximum value of 
the diagonal elements of the scale matrix.
******************************************************************************/
//void LevenbergAlgorithm::CalcAlpha(double lambda)
//{
//   int i, p;
//   double max;
//   double cur;
//
//   max = m_pScale[0][0]*m_pScale[0][0];
//   p = m_NumParams - m_pStats->GetNumHeldParams();
//   for(i = 0; i < p; i++)
//   {
//      cur = m_pScale[i][i]*m_pScale[i][i];
//      if(cur > max) {max = cur;}
//   }/* end for() */
//   
//   m_Alpha = lambda/max;
//}/* end CalcAlpha() */

/******************************************************************************
CalcUpgrade()

Compute the upgrade vector using a sequence of matrix and vector 
multiplication and inversion, as shown on page 20 of the WinPEST Manual.

Adjusted for Box-Cox Transformations ---- weights are incorporated into 
residuals prior to transformation.
******************************************************************************/
//void LevenbergAlgorithm::CalcUpgrade(void)
//{
//   int i, n, p;
//
//   p = m_NumParams - m_pStats->GetNumHeldParams();
//   n = m_NumObs - m_pStats->GetNumHeldObs();
//
//   //compute (JS)^T=S^T*J^T=S*J^T, where S^T = S, since S is a diag. matrix.
//   //S is [pXp], J^T is [pXo], and S*J^T is [pXo]
//   MatMult(m_pScale, m_pJacobT, m_pPbyO1, p, p, n);
//   MatMult(m_pPbyO1, m_pJacob, m_pPbyP1, p, n, p);
//   //multiply result by S [pxp], result is [pxp]
//   MatMult(m_pPbyP1, m_pScale, m_pPbyP2, p, p, p);
//   //add alpha*S^T*S to the result of previous step
//   for(i = 0; i < p; i++)
//   { m_pPbyP2[i][i] += (m_pScale[i][i]*m_pScale[i][i]*m_Alpha); }
//   //invert the result of the previous step   
//   MatInv(m_pPbyP2, m_pPbyP1, p);
//   //multiply iverse by S*J^T, which is presently stored in m_pPbyO1
//   MatMult(m_pPbyP1, m_pPbyO1, m_pPbyO2, p, p, n);
//   VectMult(m_pPbyO2, m_pResid, m_pTmpVec, p, n);
//
//   //premultiply result by S [pXp] and store in upgrade vector [pX1]
//   VectMult(m_pScale, m_pTmpVec, m_pUpgrade, p, p);  
//}/* end CalcUpgrade() */

/******************************************************************************
CalcGamma()

Gamma is used in the computation of beta, the optimum step size. Formulation 
of gamma is given on page 21 of the WinPEST Manual.
******************************************************************************/
//void LevenbergAlgorithm::CalcGamma(void)
//{
//   int p, n;
//   p = m_NumParams - m_pStats->GetNumHeldParams();
//   n = m_NumObs - m_pStats->GetNumHeldObs();
//
//   //gamma [ox1] = J [oxp] * u [px1]
//   VectMult(m_pJacobUW, m_pUpgrade, m_pGamma, n, p);
//}/* end CalcGamma() */

/******************************************************************************
CalcBeta()

Beta is the optimum step size for the direction specified by the upgrade 
vector. Formulation of beta is given on page 21 of the WinPEST Manual.
******************************************************************************/
//void LevenbergAlgorithm::CalcBeta(void)
//{
//   int i, n;
//   double numer;
//   double denom;
//   double wt;
//
//   n = m_NumObs - m_pStats->GetNumHeldObs();
//   numer = 0.00;
//   denom = 0.00;
//
//   for(i = 0; i < n; i++)
//   {
//      wt=GetObsWeight(m_pModel->GetObsGroupPtr()->GetObsPtr(i));
//      numer += (m_pResid[i]*m_pGamma[i]*wt);
//      denom += (m_pGamma[i]*m_pGamma[i]*wt*wt);
//   }/* end for() */
//
//   m_Beta = (numer/denom);   
//}/* end CalcBeta() */

/******************************************************************************
AdjModelParams()

Modify model parameters using beta (step size) and upgrade vector (direction).
******************************************************************************/
//void LevenbergAlgorithm::AdjModelParams(void)
//{
//   ParameterGroup * pGroup;
//   ParameterABC * pParam;
//   double upr, lwr;
//   double oldVal;
//   double curVal;
//   double adjust;
//   double range;
//   double maxAdj;
//   int i;
//
//   //must adjust the upgrade vector to account for held parameters
//   m_pStats->AdjustVector(m_pUpgrade, false);
//
//   pGroup = m_pModel->GetParamGroupPtr();
//   for(i = 0; i < m_NumParams; i++)
//   {
//      pParam = pGroup->GetParamPtr(i);
//      oldVal = pParam->GetEstimatedValueTransformed();
//      upr = pParam->GetUpperBoundTransformed();
//      lwr = pParam->GetLowerBoundTransformed();
//      range = upr - lwr;
//      maxAdj = range * m_MoveLimit;
//      /*
//      The optimal parameter adj. (not considering move limits) is 
//      defined as: beta * (ugrade vector).
//      */
//      adjust = m_Beta * m_pUpgrade[i];
//
//      /* 
//      Check the optimal adjustment against move limits to prevent large 
//      changes in parameters. We want to prevent large jumps because the 
//      numerical solution relies on a Taylor Series expansion about the 
//      current set of parameters. This is a linear approximation and 
//      will only be valid in the proximity of the current paramter set.
//      */      
//      if(fabs(adjust) > maxAdj)
//      {
//         if(adjust > 0) {adjust = maxAdj;}
//         else {adjust = -1.00 * maxAdj;}
//         m_NumMoveViols++;
//      } /* end if() */
//
//      curVal = oldVal + adjust; 
//   
//      //if move exceeds limits, only go half the distance to the limit
//      if(curVal <= lwr){ curVal = (oldVal+lwr)/2.00; m_NumLwrViols++;}
//      if(curVal >= upr){ curVal = (oldVal+upr)/2.00; m_NumUprViols++;}
//
//      pParam->SetEstimatedValueTransformed(curVal);
//   }/* end for() */   
//}/* end AdjModelParams() */

/******************************************************************************
InsertParamSet()

Insert the most recently evaluated parameter set into the list.
******************************************************************************/
//void LevenbergAlgorithm::InsertParamSet(void)
//{
//   if(m_bMS == false) return;
//
//   ParameterList * pTmp;
//
//   if(m_pList == NULL)
//   {
//      //allocate space for new list entry
//      NEW_PRINT("ParameterList", 1);
//      m_pList = new ParameterList;
//      MEM_CHECK(m_pList);
//
//      NEW_PRINT("double", m_NumParams);
//      m_pList->p.v = new double[m_NumParams];
//      MEM_CHECK(m_pList->p.v)
//
//      m_pModel->GetParamGroupPtr()->ReadParams(m_pList->p.v);
//      m_pList->pNxt = NULL;
//   }/* end if(first entry) */
//   else
//   {
//      for(pTmp = m_pList; pTmp->pNxt != NULL; pTmp = pTmp->pNxt)
//      {
//         //no-op, just advancing to end of list
//      }
//
//      //allocate space for new list entry
//      NEW_PRINT("ParameterList", 1);
//      pTmp->pNxt = new ParameterList;
//      MEM_CHECK(pTmp->pNxt);
//      pTmp = pTmp->pNxt;
//
//      NEW_PRINT("double", m_NumParams);
//      pTmp->p.v = new double[m_NumParams];
//      MEM_CHECK(pTmp->p.v)
//
//      m_pModel->GetParamGroupPtr()->ReadParams(pTmp->p.v);
//      pTmp->pNxt = NULL;
//   }/* end else(not first entry) */   
//}/* end InsertParamSet() */


/******************************************************************************
WriteMetrics()

Write out algorithm metrics and setup.
******************************************************************************/
void LevenbergAlgorithm::WriteStartingMetrics(void) {

    // Open the log file. A FILE* is used because the parameter group writes its column names through one.
    std::FILE* pFile = std::fopen(kOutputFile.data(), "a");
    if (pFile == nullptr) { return; }

    // Log the algorithm setup information
    std::string text = "Algorithm         : Levenberg-Marquardt\n";
    text += std::format("Max Iterations    : {}\n", m_NumIterationMaximum);
    text += std::format("Objective Tolerance : {:f}\n", m_ObjectiveToleranceMaximum);
    text += std::format("Step Tolerance   : {:f}\n", m_StepToleranceMaximum);

    // Write the column headings of the results table, with the parameter names written by the parameter group
    text += std::format("Run   {:<12}  ", "Objective"); // TODO: align columns
    std::fputs(text.c_str(), pFile);
    m_pParamGroup->Write(pFile, WRITE_BNR);
    std::fputs("Convergence\n", pFile);

    // Close the log file
    std::fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteEndingMetrics(void) {
    // TODO: Move htis to the write utility class

    // Open the log file. A FILE* is used because the optimal solution is written through one.
    std::FILE* pFile = std::fopen(kOutputFile.data(), "a");
    if (pFile == nullptr) { return; }

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    std::string metrics = "\nAlgorithm Metrics\n";
    metrics += "Algorithm               : Levenberg-Marquardt\n";
    metrics += std::format("Actual Objective Convergence  : {:E}\n", m_ObjectiveTolerance);
    metrics += std::format("Actual Step Convergence       : {:f}\n", m_StepSize * m_StepSizeScaleFactor);
    metrics += std::format("Actual Iterations      : {}\n", m_Iteration);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the analysis resumed from, and the state of its checkpoint
        metrics += std::format("Warm Start              : Resumed from iteration {} ({})\n", m_ResumedIteration, StatusName(m_ResumedStatus));

        // Model solves needed to finish an interrupted iteration. Solves found in the cache are not counted.
        if (m_ResumedSolves >= 0) {
            metrics += std::format("Warm Start Model Solves : {} model solves to finish iteration {}\n", m_ResumedSolves, m_ResumedIteration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& note : m_WarmStartNotes) {
            metrics += std::format("Warm Start Note         : {}\n", note);
        }
    }
    std::fputs(metrics.c_str(), pFile);

    // Report if the analysis converged
    if (m_ObjectiveTolerance <= m_ObjectiveToleranceMaximum) {
        std::fputs("Algorithm successfully converged on a solution\n", pFile);
    } else {
        std::fputs("Algorithm failed to converge on a solution, more iterations may be needed\n", pFile);
    }

    // Close the log file
    std::fclose(pFile);
}

/******************************************************************************
LEV_Program()

Create a model and solve using the Levenber-Marquardt algorithm.
******************************************************************************/
void LEV_Program(int argc, StringType argv[]) {
   
    // Get the rank of the process 
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine the behavior based on rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        // Create the LM algorithm
        LevenbergAlgorithm* LM = new LevenbergAlgorithm();

        // Begin the primary worker operations. This transfers information to the secondary workers and manages the solution process
        LM->Optimize();

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine
        // Create and setup the secondary worker, telling it to configure from MPI
        ModelWorker worker = ModelWorker(true);

        // Start the work in the processor 
        worker.WorkMPI();

        // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
    }

} 

/******************************************************************************
GMLMS_Program()

Create a model and solve using the Levenber-Marquardt algorithm with 
multi-starts.
******************************************************************************/
// Todo: update this function
//void GMLMS_Program(int argc, StringType argv[])
//{
//   NEW_PRINT("Model", 1);
//   ModelABC * model = new Model;
//   MEM_CHECK(model);
//
//   if(model->GetObjFuncId() == OBJ_FUNC_WSSE) 
//   { 
//      NEW_PRINT("LevenbergAlgorithm", 1);
//      LevenbergAlgorithm * LA = new LevenbergAlgorithm(model, true);
//      MEM_CHECK(LA);
//
//      LA->Calibrate(); 
//      delete LA;
//   }
//   else 
//   { 
//      printf("GML-MS algorithm can only be used for regression.\n");
//   }/* end else() */
//   
//   delete model;
//} /* end GMLMS_Program() */
