/**************************************************************************************************************************************************************

Regression statistics evaluates a model about the parameter values given in the input file and reports the statistics of a weighted least-squares regression.
See RegressionStatistics.h for an overview, and MathClass for the equations of each statistic.

The analysis proceeds in four steps:
1. Solve the base point (the parameter values of the input file) and one perturbed point per parameter, and build the Jacobian by forward differences.
2. Hold out observations and parameters that are insensitive, so that they do not make the normal matrix singular.
3. Compute the requested statistics. Beale's and Linssen's measures solve the model at 2 further points per parameter.
4. Write the statistics to the output file and the console.

All solves at a step are sent to the workers together, so they are solved in parallel.

**************************************************************************************************************************************************************/

// Include the class header
#include "RegressionStatistics.h"

// Include custom classes
#include "StatUtility.h"                                                         // Distributions and residual tests (FdistInvCDF, RunsTest, ...)

// Include C++ classes
#include <cmath>                                                                 // std::sqrt, std::abs and std::isfinite
#include <format>                                                                // std::format, for messages and output
#include <iostream>                                                              // std::cout, for messages
#include <ranges>                                                                // std::ranges::all_of


/**************************************************************************************************************************************************************
CTOR

Reads the settings from the BeginMathAndStats block, then the BeginMoreStats block, of the input file. Without either block, no statistics are selected and only
the fit of the model to the observations is reported.
**************************************************************************************************************************************************************/
RegressionStatistics::RegressionStatistics() {

    // Every parameter starts with the default finite difference increment
    m_Settings.increments = std::vector<double>(m_pParamGroup->GetNumParams(), 0.001);

    // Read the input file into memory
    ConfigFile config(GetInFileName(), "RegressionStatistics::CTOR");

    // Read the settings blocks, if the input file has them
    ReadSettingsBlock(config, "BeginMathAndStats", "EndMathAndStats", true);
    config.Rewind();
    ReadSettingsBlock(config, "BeginMoreStats", "EndMoreStats", false);

    IncCtorCount();
}

/**************************************************************************************************************************************************************
ReadSettingsBlock()

Reads one settings block. The two blocks accept the same keywords, but differ in three ways, kept from the original program:
- A BeginMathAndStats block first clears the choice of statistics, so only the statistics it lists are reported. BeginMoreStats adds to the choice.
- In BeginMathAndStats, selecting any statistic also cancels an earlier NoStats.

Keywords are found by searching the line, so the order of the checks matters where one keyword contains another. A setting that cannot be read keeps its
value. Unknown keywords are ignored.
**************************************************************************************************************************************************************/
void RegressionStatistics::ReadSettingsBlock(ConfigFile& config, std::string_view beginToken, std::string_view endToken, bool isMathAndStats) {

    // The block is optional
    if (!config.Check(beginToken)) {
        return;
    }

    // Check that the block is closed, then return to its start
    config.Find(endToken);
    config.Rewind();
    config.Find(beginToken);

    RegressionStatisticsSettings& settings = m_Settings;
    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Selects or clears every statistic at once
    const auto setAllStatistics = [&settings](bool value) {
        settings.standardDeviation = value;
        settings.standardError = value;
        settings.correlation = value;
        settings.normalPlot = value;
        settings.beale = value;
        settings.linssen = value;
        settings.cooksD = value;
        settings.dfbetas = value;
        settings.matrices = value;
        settings.confidenceIntervals = value;
        settings.sensitivities = value;
        settings.runsTest = value;
        settings.autorunTest = value;
        settings.modelSelection = value;
    };

    // Selects one statistic
    const auto select = [&settings, isMathAndStats](bool& statistic) {
        statistic = true;
        if (isMathAndStats) { settings.noStatistics = false; }
    };

    // Reads the finite difference increments that follow the keyword, one per parameter. Parameters without a value take the first value, and a value
    // that is not a number counts as 0, like atof().
    const auto readIncrements = [&settings, numberOfParameters](const std::string& line) {
        const std::vector<std::string> values = SplitTokens(line);
        const int numberOfValues = static_cast<int>(values.size()) - 1;

        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            double increment = 0.0;
            if (entryParameter < numberOfValues) {
                ReadFieldValue(values[entryParameter + 1], 0, increment);
            } else {
                increment = settings.increments[0];
            }
            settings.increments[entryParameter] = increment;
        }
    };

    // A BeginMathAndStats block replaces the default choice of statistics
    if (isMathAndStats) {
        settings.noStatistics = false;
        setAllStatistics(false);
    }

    // Read each line of the block
    for (std::string line = config.Next(); !Contains(line, endToken); line = config.Next()) {

        if (Contains(line, "DiffType")) {
            // Only forward differences are implemented, so the difference type is not used
        }
        else if (Contains(line, "DiffIncType")) {
            // Set the finite difference increment type. An unknown name keeps the current type.
            const std::string name = ToLower(Field(line, 1));
            if (Contains(name, "range-relative")) { settings.incrementType = FD_RANGE_REL; }
            else if (Contains(name, "value-relative")) { settings.incrementType = FD_VALUE_REL; }
            else if (Contains(name, "absolute")) { settings.incrementType = FD_ABSOLUTE; }
            else if (Contains(name, "optimal")) { settings.incrementType = FD_OPTIMAL; }
        }
        else if (Contains(line, "DiffRelIncrement")) {
            // Set the increments. This keyword always uses range-relative increments.
            readIncrements(line);
            settings.incrementType = FD_RANGE_REL;
        }
        else if (Contains(line, "DiffIncrement")) {
            // Set the increments
            readIncrements(line);
        }
        else if (Contains(line, "DiffMinIncrement")) {
            // Set the smallest value-relative step
            ReadFieldValue(line, 1, settings.minimumIncrement);
        }
        else if (Contains(line, "CI_Pct")) {
            // Set the confidence level of the confidence intervals. A level outside 0 to 100 uses 95.
            ReadFieldValue(line, 1, settings.confidencePercent);
            if ((settings.confidencePercent < 0.0) || (settings.confidencePercent > 100.0)) { settings.confidencePercent = 95.0; }
        }
        else if (Contains(line, "Default")) {
            // Select the standard deviation, standard errors and correlation
            settings.noStatistics = false;
            setAllStatistics(false);
            settings.standardDeviation = true;
            settings.standardError = true;
            settings.correlation = true;
            settings.holdInsensitiveParameters = true;
            settings.holdInsensitiveObservations = true;
        }
        else if (Contains(line, "AllStats")) {
            // Select every statistic
            settings.noStatistics = false;
            setAllStatistics(true);
            settings.holdInsensitiveParameters = true;
            settings.holdInsensitiveObservations = true;
        }
        else if (Contains(line, "NoStats")) {
            // Report nothing
            settings.noStatistics = true;
            setAllStatistics(false);
            settings.holdInsensitiveParameters = false;
            settings.holdInsensitiveObservations = false;
        }
        else if (Contains(line, "BestBoxCox")) {
            // The search for the best Box-Cox transformation ran a separate OSTRICH analysis and is not available
            LogError(ERR_FILE_IO, "BestBoxCox is not available for regression statistics and has been ignored.");
        }
        else if (Contains(line, "StdDev")) { select(settings.standardDeviation); }
        else if (Contains(line, "StdErr")) { select(settings.standardError); }
        else if (Contains(line, "CorrCoeff")) { select(settings.correlation); }
        else if (Contains(line, "NormPlot")) { select(settings.normalPlot); }
        else if (Contains(line, "Beale")) { select(settings.beale); }
        else if (Contains(line, "Linssen")) { select(settings.linssen); }
        else if (Contains(line, "CooksD")) { select(settings.cooksD); }
        else if (Contains(line, "DFBETAS")) { select(settings.dfbetas); }
        else if (Contains(line, "Matrices")) { select(settings.matrices); }
        else if (Contains(line, "Confidence")) { select(settings.confidenceIntervals); }
        else if (Contains(line, "Sensitivity")) { select(settings.sensitivities); }
        else if (Contains(line, "RunsTest")) { select(settings.runsTest); }
        else if (Contains(line, "AutorunFunction")) { select(settings.autorunTest); }
        else if (Contains(line, "MMRI")) { select(settings.modelSelection); }
        else if (Contains(line, "ExcludeInsensitiveParameters")) { settings.holdInsensitiveParameters = true; }
        else if (Contains(line, "IncludeInsensitiveParameters")) { settings.holdInsensitiveParameters = false; }
        else if (Contains(line, "ExcludeInsensitiveObservations")) { settings.holdInsensitiveObservations = true; }
        else if (Contains(line, "IncludeInsensitiveObservations")) { settings.holdInsensitiveObservations = false; }
    }
}


/**************************************************************************************************************************************************************
CalculateStatistics()

Runs the analysis: solves the model as needed, computes the statistics and writes them. Regression statistics do not have iterations to resume, so a warm
start request is reported and a new analysis is performed.
**************************************************************************************************************************************************************/
void RegressionStatistics::CalculateStatistics() {

    // The statistics are those of a weighted least-squares regression
    if (m_ObjFuncId != OBJ_FUNC_WSSE) {
        StopWithError("Regression statistics require the WSSE objective function.", ERR_FILE_IO);
    }

    // Warm start is not available. Report the request and continue with a new analysis.
    if (m_bWarmStart) {
        const std::string message = "Warm start is not available for regression statistics. A new analysis will be performed.";
        LogError(ERR_FILE_IO, message.c_str());
        std::cout << message << std::endl;
    }

    // Write the setup to the output file
    WriteSetup2("RegressionStatistics", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());

    // Each solve returns the weighted residual of every observation. Configure the workers for this.
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
    SetResidualObjectives();
    ConfigureWorkers(std::vector<int>(numberOfMpiProcesses, 0));

    // Solve the model and compute the statistics, unless NoStats was requested
    if (!m_Settings.noStatistics) {
        EvaluateJacobian();
        FindInsensitiveTerms();
        CalculateRegression();
    }

    // All solves are complete, so let the workers finish
    TerminateWorkers();

    // Write the statistics to the output file, then to the console
    std::FILE* pFile = std::fopen("OstOutput0.txt", "a");
    if (pFile != nullptr) {
        WriteStatistics(pFile);
        WriteFiniteDifferenceMetrics(pFile);
        std::fclose(pFile);
    }
    WriteStatistics(stdout);
}


/**************************************************************************************************************************************************************
SolveResiduals()

Solves each parameter set and returns the weighted residuals of each, in the same order. A failed solve has no residuals to use, so the analysis stops.

Sending a parameter set to a worker also writes it into the parameter group, so the parameter group is returned to the estimates afterwards. The output reports
the parameter values from the parameter group.
**************************************************************************************************************************************************************/
Matrix RegressionStatistics::SolveResiduals(const Matrix& parameterSets) {

    // Solve every parameter set, in parallel across the workers
    Matrix residuals;
    ManageMultiObjectiveIterations(parameterSets, 0, residuals);

    // Return the parameter group to the estimates
    for (std::size_t entryParameter = 0; entryParameter < m_Estimates.size(); entryParameter++) {
        m_pParamGroup->GetParamPtr(static_cast<int>(entryParameter))->SetEstimatedValueTransformed(m_Estimates[entryParameter]);
    }

    // A failed solve returns infinite residuals
    const auto isFinite = [](double value) { return std::isfinite(value); };
    for (const std::vector<double>& setResiduals : residuals) {
        if (!std::ranges::all_of(setResiduals, isFinite)) {
            StopWithError("The model failed to solve, or produced a non-finite result, for a parameter set needed by regression statistics.", ERR_MODL_EXE);
        }
    }
    return residuals;
}

/**************************************************************************************************************************************************************
EvaluateJacobian()

Solves the base point, then one perturbed point per parameter, and builds the Jacobian by forward differences. The base point is the estimated value of each
parameter, which are the values given in the input file.

Any parameter that no observation responds to may have been given too small a step. Unless the steps were already range-relative, those parameters are
solved again with a range-relative step before the Jacobian is used.
**************************************************************************************************************************************************************/
void RegressionStatistics::EvaluateJacobian() {

    const int numberOfParameters = m_pParamGroup->GetNumParams();
    const int numberOfObservations = m_pObsGroup->GetNumObs();

    // Parameter values the statistics are computed about
    m_Estimates.clear();
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_Estimates.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetEstimatedValueTransformed());
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Base point
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_Residuals = SolveResiduals({ m_Estimates })[0];
    m_JacobianSolves += 1;
    m_Objective = SumOfSquares(m_Residuals);

    // Recover the simulated value of each observation from its weighted residual, weight x (measured - simulated). An observation with a weight of zero
    // has a residual of zero whatever its simulated value, so its simulated value is not known.
    m_Simulated.clear();
    for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
        Observation* pObservation = m_pObsGroup->GetObsPtr(entryObservation);
        const double weight = GetObsWeight(pObservation);
        const double measured = pObservation->GetMeasuredVal(false, false);
        m_Simulated.push_back((weight != 0.0) ? measured - m_Residuals[entryObservation] / weight : std::nan(""));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Finite difference steps
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Returns the step of a parameter for an increment type other than optimal
    const auto stepFor = [this](int entryParameter, FiniteDiffIncType incrementType) {
        ParameterABC* pParameter = m_pParamGroup->GetParamPtr(entryParameter);
        return FiniteDifferenceStep(incrementType, m_Settings.increments[entryParameter], m_Estimates[entryParameter],
                                    pParameter->GetLowerBoundTransformed(), pParameter->GetUpperBoundTransformed(), m_Settings.minimumIncrement);
    };

    if (m_Settings.incrementType == FD_OPTIMAL) {
        m_Steps = FindOptimalSteps();
    } else {
        m_Steps.clear();
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            m_Steps.push_back(stepFor(entryParameter, m_Settings.incrementType));
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Perturbed points: parameter j moved by its step, the others at their estimates
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    Matrix perturbedPoints;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        std::vector<double> point = m_Estimates;
        point[entryParameter] += m_Steps[entryParameter];
        perturbedPoints.push_back(point);
    }
    Matrix perturbedResiduals = SolveResiduals(perturbedPoints);
    m_JacobianSolves += numberOfParameters;

    m_Jacobian = ForwardDifferenceJacobian(m_Residuals, perturbedResiduals, m_Steps);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Try insensitive parameters again with a range-relative step
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_Settings.incrementType == FD_RANGE_REL) {
        return;
    }

    std::vector<int> retryParameters;
    const std::vector<bool> insensitiveParameters = FindInsensitiveColumns(m_Jacobian);
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        if (insensitiveParameters[entryParameter]) { retryParameters.push_back(entryParameter); }
    }
    if (retryParameters.empty()) {
        return;
    }

    // Solve the retried parameters at their new perturbed points
    Matrix retryPoints;
    for (const int entryParameter : retryParameters) {
        m_Steps[entryParameter] = stepFor(entryParameter, FD_RANGE_REL);
        std::vector<double> point = m_Estimates;
        point[entryParameter] += m_Steps[entryParameter];
        retryPoints.push_back(point);
    }
    const Matrix retryResiduals = SolveResiduals(retryPoints);
    m_JacobianSolves += static_cast<int>(retryPoints.size());

    // Replace their results and rebuild the Jacobian
    for (std::size_t entryRetry = 0; entryRetry < retryParameters.size(); entryRetry++) {
        perturbedResiduals[retryParameters[entryRetry]] = retryResiduals[entryRetry];
    }
    m_Jacobian = ForwardDifferenceJacobian(m_Residuals, perturbedResiduals, m_Steps);
}

/**************************************************************************************************************************************************************
FindOptimalSteps()

Finds the optimal finite difference step of each parameter (see the OptimalStepSearch functions in MathClass). Every parameter is searched at once: each round
solves value + step and value - step for every parameter still searching, with the other parameters at their estimates. Requires the base point to be solved.
**************************************************************************************************************************************************************/
std::vector<double> RegressionStatistics::FindOptimalSteps() {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Start a search for each parameter
    std::vector<OptimalStepSearch> searches;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        searches.push_back(StartOptimalStepSearch(m_Estimates[entryParameter]));
    }

    // Search until every parameter has its step
    while (true) {

        // Parameters that need another round
        std::vector<int> searching;
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            if (ContinueOptimalStepSearch(searches[entryParameter])) { searching.push_back(entryParameter); }
        }
        if (searching.empty()) {
            break;
        }

        // Two points per parameter: value + step, then value - step
        Matrix points;
        for (const int entryParameter : searching) {
            std::vector<double> upper = m_Estimates;
            std::vector<double> lower = m_Estimates;
            upper[entryParameter] += searches[entryParameter].step;
            lower[entryParameter] -= searches[entryParameter].step;
            points.push_back(upper);
            points.push_back(lower);
        }
        const Matrix residuals = SolveResiduals(points);
        m_OptimalStepSolves += static_cast<int>(points.size());

        // Revise each step from the objectives of its two points
        for (std::size_t entrySearch = 0; entrySearch < searching.size(); entrySearch++) {
            const double upperObjective = SumOfSquares(residuals[2 * entrySearch]);
            const double lowerObjective = SumOfSquares(residuals[2 * entrySearch + 1]);
            UpdateOptimalStepSearch(searches[searching[entrySearch]], m_Objective, upperObjective, lowerObjective);
        }
    }

    // Round each step so that value + step is exact
    std::vector<double> steps;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        steps.push_back(RoundStepToValue(m_Estimates[entryParameter], searches[entryParameter].step));
    }
    return steps;
}

/**************************************************************************************************************************************************************
FindInsensitiveTerms()

Finds the observations and parameters that the Jacobian shows to be insensitive. They are held out of the statistics if the settings allow it; otherwise each
is reported. A Jacobian that is insensitive throughout cannot give any statistics, so the analysis stops.
**************************************************************************************************************************************************************/
void RegressionStatistics::FindInsensitiveTerms() {

    if (IsCompletelyInsensitive(m_Jacobian)) {
        StopWithError("The Jacobian matrix is completely insensitive: no observation changes when the parameters are perturbed, so no statistics can be "
                      "computed.", ERR_JACOBIAN);
    }

    // Observations
    const std::vector<bool> insensitiveObservations = FindInsensitiveRows(m_Jacobian);
    m_HeldObservations = std::vector<bool>(insensitiveObservations.size(), false);
    m_NumHeldObservations = 0;
    for (std::size_t entryObservation = 0; entryObservation < insensitiveObservations.size(); entryObservation++) {
        if (!insensitiveObservations[entryObservation]) { continue; }

        if (m_Settings.holdInsensitiveObservations) {
            m_HeldObservations[entryObservation] = true;
            m_NumHeldObservations++;
        } else {
            const std::string name = m_pObsGroup->GetObsPtr(static_cast<int>(entryObservation))->GetName();
            LogError(ERR_INS_OBS, std::format("{} appears to be insensitive", name).c_str());
        }
    }
    if (m_NumHeldObservations > 0) {
        LogError(ERR_JACOBIAN, std::format("Jacobian has {} insensitive observations", m_NumHeldObservations).c_str());
    }

    // Parameters
    const std::vector<bool> insensitiveParameters = FindInsensitiveColumns(m_Jacobian);
    m_HeldParameters = std::vector<bool>(insensitiveParameters.size(), false);
    m_NumHeldParameters = 0;
    for (std::size_t entryParameter = 0; entryParameter < insensitiveParameters.size(); entryParameter++) {
        if (!insensitiveParameters[entryParameter]) { continue; }

        if (m_Settings.holdInsensitiveParameters) {
            m_HeldParameters[entryParameter] = true;
            m_NumHeldParameters++;
        } else {
            const std::string name = m_pParamGroup->GetParamPtr(static_cast<int>(entryParameter))->GetName();
            LogError(ERR_INS_PARM, std::format("{} appears to be insensitive", name).c_str());
        }
    }
    if (m_NumHeldParameters > 0) {
        LogError(ERR_JACOBIAN, std::format("Jacobian has {} insensitive parameters", m_NumHeldParameters).c_str());
    }
}

/**************************************************************************************************************************************************************
ParameterSetFromIncluded()

Returns a full parameter set from the values of the included parameters. Held parameters stay at their estimates.
**************************************************************************************************************************************************************/
std::vector<double> RegressionStatistics::ParameterSetFromIncluded(const std::vector<double>& includedValues) {

    std::vector<double> parameterSet = m_Estimates;
    std::size_t entryIncluded = 0;
    for (std::size_t entryParameter = 0; entryParameter < parameterSet.size(); entryParameter++) {
        if (!m_HeldParameters[entryParameter]) {
            parameterSet[entryParameter] = includedValues[entryIncluded];
            entryIncluded++;
        }
    }
    return parameterSet;
}


/**************************************************************************************************************************************************************
CalculateRegression()

Computes the requested statistics over the included observations (n) and parameters (p). If the normal matrix cannot be inverted, the statistics that need
its inverse are reported as unavailable and turned off.
**************************************************************************************************************************************************************/
void RegressionStatistics::CalculateRegression() {

    RegressionStatisticsSettings& settings = m_Settings;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Quantities over the included observations and parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_IncludedJacobian = RemoveHeldRowsAndColumns(m_Jacobian, m_HeldObservations, m_HeldParameters);
    m_IncludedResiduals = RemoveHeldEntries(m_Residuals, m_HeldObservations);
    m_IncludedEstimates = RemoveHeldEntries(m_Estimates, m_HeldParameters);
    const int n = static_cast<int>(m_IncludedResiduals.size());
    const int p = static_cast<int>(m_IncludedEstimates.size());

    // The regression needs more observations than parameters
    if (n <= p) {
        StopWithError(std::format("Regression statistics need more observations than parameters, but {} observations and {} parameters are included.",
                                  n, p), ERR_BAD_DOF);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Normal matrix and its inverse
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_Normal = NormalMatrix(m_IncludedJacobian);
    m_InverseNormal = InvertMatrix(m_Normal);

    if (!m_InverseNormal) {
        LogError(ERR_SING_MAT, "Could not invert normal matrix (J^T Q J). As such,");
        LogError(ERR_CONTINUE, "the following statistics will not be computed:");
        LogError(ERR_CONTINUE, "  (1)  parameter variance-covariance,");
        LogError(ERR_CONTINUE, "  (2)  parameter standard error, ");
        LogError(ERR_CONTINUE, "  (3)  parameter correlation, ");
        LogError(ERR_CONTINUE, "  (4)  linear confidence intervals, ");
        LogError(ERR_CONTINUE, "  (5)  influential observations, and");
        LogError(ERR_CONTINUE, "  (6)  linearity measures.");
        settings.standardError = false;
        settings.correlation = false;
        settings.confidenceIntervals = false;
        settings.cooksD = false;
        settings.dfbetas = false;
        settings.beale = false;
        settings.linssen = false;
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Fit of the simulated values to the measured values
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    std::vector<double> measured;
    std::vector<double> simulated;
    std::vector<double> weightedMeasured;
    std::vector<double> weightedSimulated;
    for (int entryObservation = 0; entryObservation < m_pObsGroup->GetNumObs(); entryObservation++) {
        if (m_HeldObservations[entryObservation]) { continue; }

        Observation* pObservation = m_pObsGroup->GetObsPtr(entryObservation);
        const double weight = GetObsWeight(pObservation);
        measured.push_back(pObservation->GetMeasuredVal(false, false));
        simulated.push_back(m_Simulated[entryObservation]);
        weightedMeasured.push_back(weight * measured.back());
        weightedSimulated.push_back(weightedMeasured.back() - m_Residuals[entryObservation]);
    }
    m_RawRy = PearsonCorrelation(measured, simulated);
    m_WeightedRy = PearsonCorrelation(weightedMeasured, weightedSimulated);

    // Error variance, from the WSSE of the included observations
    m_AdjustedObjective = SumOfSquares(m_IncludedResiduals);
    m_Variance = m_AdjustedObjective / static_cast<double>(n - p);

    // Parameter variance-covariance
    if (m_InverseNormal) {
        m_Covariance = CovarianceMatrix(*m_InverseNormal, m_Variance);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Tests of the residuals
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (settings.normalPlot) {
        m_NormalPlot = CalculateNormalProbabilityPlot(m_IncludedResiduals);
    }

    if (settings.runsTest) {
        // RunsTest() takes a modifiable array, so pass a copy
        std::vector<double> residuals = m_IncludedResiduals;
        RunsTestResult result;
        result.success = RunsTest(residuals.data(), n, &result.positive, &result.negative, &result.runs, &result.lowerCritical, &result.upperCritical);
        m_RunsTest = result;
    }

    if (settings.autorunTest) {
        // AutorunFunctionTest() takes a modifiable array, so pass a copy
        std::vector<double> residuals = m_IncludedResiduals;
        AutorunTestResult result;
        AutorunFunctionTest(residuals.data(), n, &result.r1, &result.variance, &result.approximateVariance, &result.median, &result.surpluses,
                            &result.deficits, &result.surplusPairs, &result.lowerCritical, &result.upperCritical);
        m_AutorunTest = result;
    }

    if (settings.modelSelection) {
        m_ModelSelection = CalculateModelSelectionCriteria(m_AdjustedObjective, n, p);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Statistics that need the inverse of the normal matrix (turned off above if it could not be inverted)
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (settings.confidenceIntervals) {
        m_ConfidenceIntervals = ParameterConfidenceIntervals(m_IncludedEstimates, m_Covariance, n - p, settings.confidencePercent);
    }

    if (settings.beale || settings.linssen) {
        CalculateNonlinearity();
    }

    if (settings.cooksD || settings.dfbetas) {
        const Matrix hat = HatMatrix(m_IncludedJacobian, *m_InverseNormal);
        if (settings.cooksD) {
            m_CooksDistance = CalculateCooksDistance(m_IncludedResiduals, hat, m_Variance, p);
        }
        if (settings.dfbetas) {
            m_Dfbetas = CalculateDfbetas(m_IncludedResiduals, hat, ChangeMatrix(m_IncludedJacobian, *m_InverseNormal), m_Variance);
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Sensitivities
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (settings.sensitivities) {
        // The one-percent sensitivities use the Jacobian without the observation weights
        Matrix unweightedJacobian = m_IncludedJacobian;
        std::size_t entryIncluded = 0;
        for (int entryObservation = 0; entryObservation < m_pObsGroup->GetNumObs(); entryObservation++) {
            if (m_HeldObservations[entryObservation]) { continue; }

            const double weight = GetObsWeight(m_pObsGroup->GetObsPtr(entryObservation));
            for (double& entry : unweightedJacobian[entryIncluded]) { entry = (weight != 0.0) ? entry / weight : 0.0; }
            entryIncluded++;
        }
        m_Sensitivities = ScaledSensitivities(m_IncludedJacobian, unweightedJacobian, m_IncludedEstimates);
    }
}

/**************************************************************************************************************************************************************
CalculateNonlinearity()

Solves the model at the 2p parameter sets of the nonlinearity measures, then computes Beale's and Linssen's measures. The measures compare weighted simulated
values, weight x simulated, which are weight x measured - residual.
**************************************************************************************************************************************************************/
void RegressionStatistics::CalculateNonlinearity() {

    const int n = static_cast<int>(m_IncludedResiduals.size());
    const int p = static_cast<int>(m_IncludedEstimates.size());

    // F statistic for p and n - p degrees of freedom at the 95% level
    const double fStatistic = FdistInvCDF(p, n - p, 0.95);

    // Solve the parameter sets, with the held parameters at their estimates
    const Matrix sampleParameters = NonlinearitySampleParameters(m_IncludedEstimates, m_Covariance, fStatistic);
    Matrix parameterSets;
    for (const std::vector<double>& sample : sampleParameters) {
        parameterSets.push_back(ParameterSetFromIncluded(sample));
    }
    const Matrix sampleResiduals = SolveResiduals(parameterSets);
    m_NonlinearitySolves += static_cast<int>(parameterSets.size());

    // Weighted simulated values of the included observations, from the residuals of a solve
    const auto weightedSimulated = [this](const std::vector<double>& residuals) {
        std::vector<double> values;
        for (int entryObservation = 0; entryObservation < m_pObsGroup->GetNumObs(); entryObservation++) {
            if (m_HeldObservations[entryObservation]) { continue; }

            Observation* pObservation = m_pObsGroup->GetObsPtr(entryObservation);
            values.push_back(GetObsWeight(pObservation) * pObservation->GetMeasuredVal(false, false) - residuals[entryObservation]);
        }
        return values;
    };

    Matrix sampleSimulated;
    for (const std::vector<double>& residuals : sampleResiduals) {
        sampleSimulated.push_back(weightedSimulated(residuals));
    }

    m_Nonlinearity = CalculateNonlinearityMeasures(m_IncludedJacobian, m_IncludedEstimates, weightedSimulated(m_Residuals), sampleParameters,
                                                   sampleSimulated, m_Variance, fStatistic);
}


/**************************************************************************************************************************************************************
WriteStatistics()

Writes the statistics, in the layout of the original OSTRICH regression statistics. Statistics of held observations and parameters are written as
not_computed (or n/a for correlations).
**************************************************************************************************************************************************************/
void RegressionStatistics::WriteStatistics(std::FILE* pFile) {

    if (m_Settings.noStatistics) {
        return;
    }

    const RegressionStatisticsSettings& settings = m_Settings;
    const int numberOfObservations = m_pObsGroup->GetNumObs();
    const int numberOfParameters = m_pParamGroup->GetNumParams();
    const int n = static_cast<int>(m_IncludedResiduals.size());

    // Writes text to the file
    const auto write = [pFile](const std::string& text) { std::fputs(text.c_str(), pFile); };

    // Position of each parameter among the included parameters, or -1 if it is held
    std::vector<int> includedParameter(numberOfParameters, -1);
    for (int entryParameter = 0, entryIncluded = 0; entryParameter < numberOfParameters; entryParameter++) {
        if (!m_HeldParameters[entryParameter]) { includedParameter[entryParameter] = entryIncluded++; }
    }

    // Position of each observation among the included observations, or -1 if it is held
    std::vector<int> includedObservation(numberOfObservations, -1);
    for (int entryObservation = 0, entryIncluded = 0; entryObservation < numberOfObservations; entryObservation++) {
        if (!m_HeldObservations[entryObservation]) { includedObservation[entryObservation] = entryIncluded++; }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Objective, and a note on held observations and parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    write("\nStatistical Output\n");
    write(std::format("\nUntransformed WSSE : {:E}\n", m_Objective));

    if ((m_NumHeldObservations > 0) || (m_NumHeldParameters > 0)) {
        write("********************** NOTE **********************\n");
        if (settings.holdInsensitiveObservations && settings.holdInsensitiveParameters) {
            write(std::format("Insensitive observations ({}) and/or parameters ({})\n", m_NumHeldObservations, m_NumHeldParameters));
            write("were detected and have not been included in the \n");
            write("following statistical calculations.\n");
        } else if (settings.holdInsensitiveObservations) {
            write(std::format("Insensitive observations ({}) were detected and have \n", m_NumHeldObservations));
            write("not been included in the following statistical \n");
            write("calculations.\n");
        } else {
            write(std::format("Insensitive parameters ({}) were detected and have \n", m_NumHeldParameters));
            write("not been included in the following statistical \n");
            write("calculations.\n");
        }
        write("**************************************************\n");
        write(std::format("\nAdjusted Obj.Func. : {:E}\n", m_AdjustedObjective));

        if (settings.holdInsensitiveParameters) {
            write("\nParameter      Value            Sensitive?\n");
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                ParameterABC* pParameter = m_pParamGroup->GetParamPtr(entryParameter);
                write(std::format("{:<14} ", pParameter->GetName()));
                pParameter->Write(pFile, WRITE_SCI);
                write(m_HeldParameters[entryParameter] ? "  NO\n" : "  YES\n");
            }
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Residuals and the fit of the model
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    write("\nObservation Residuals\n");
    write("Observation    Measured       Simulated      Weight          Residual(Transformed and Weighted)");
    if (settings.holdInsensitiveObservations) { write("   Sensitive?"); }
    write("\n");

    for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
        Observation* pObservation = m_pObsGroup->GetObsPtr(entryObservation);
        write(std::format("{:<12}  {:E}  {:E}  {:E}  {:+E}   ", pObservation->GetName(), pObservation->GetMeasuredVal(false, false),
                          m_Simulated[entryObservation], GetObsWeight(pObservation), m_Residuals[entryObservation]));
        if (settings.holdInsensitiveObservations) { write(m_HeldObservations[entryObservation] ? "   NO" : "   YES"); }
        write("\n");
    }

    write("\nCorrelation between raw measured and simulated observations (no transformation or weighting)\n");
    write(std::format("Ry         : {:6.3f}\n", m_RawRy));
    write(std::format("Ry-squared : {:6.3f}\n", m_RawRy * m_RawRy));

    write("\nCorrelation between measured and simulated observations (with transformation and weighting)\n");
    write(std::format("Rw         : {:6.3f}\n", m_WeightedRy));
    write(std::format("Rw-squared : {:6.3f}\n", m_WeightedRy * m_WeightedRy));

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Tests of the residuals
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_RunsTest) {
        const RunsTestResult& runs = *m_RunsTest;
        write("\nRuns Test on Residuals\n");
        write("NOTE: Residuals of zero are counted as positive.\n");
        if (runs.success) {
            write(std::format("Positive Residuals : {}\n", runs.positive));
            write(std::format("Negative Residuals : {}\n", runs.negative));
            write(std::format("Number of Runs     : {}\n", runs.runs));
            write(std::format("Lower-tail critical value (alpha=0.1) : {}\n", runs.lowerCritical));
            write(std::format("Upper-tail critical value (alpha=0.1) : {}\n", runs.upperCritical));
            const bool clustered = (runs.runs < runs.lowerCritical) || (runs.runs > runs.upperCritical);
            write(clustered ? "Runs appear to be clustered (i.e. non-random)\n" : "Runs appear to be randomly distributed\n");
        } else {
            write("The Runs Test was unsuccessful\n");
        }
    }

    if (m_AutorunTest) {
        const AutorunTestResult& autorun = *m_AutorunTest;
        write("\nAutorun Function Test for Lag-1 Autocorrelation of Residuals\n");
        write(std::format("Lag-1 Autorun Function (r1)           : {:f}\n", autorun.r1));
        write(std::format("Variance of Lag-1 Autorun Function    : {:f}\n", autorun.variance));
        write(std::format("Approximate Lag-1 Variance            : {:f}\n", autorun.approximateVariance));
        write(std::format("Std. Dev. of Lag-1 Autorun Function   : {:f}\n", std::sqrt(autorun.variance)));
        write(std::format("Median Residual (m)                   : {:f}\n", autorun.median));
        write(std::format("Number of Surpluses (ei > m)          : {}\n", autorun.surpluses));
        write(std::format("Number of Deficits  (ei <= m)         : {}\n", autorun.deficits));
        write(std::format("Number of Lag-1 Surplus Pairs (n1)    : {}\n", autorun.surplusPairs));
        write(std::format("Lower-tail critical value (alpha=0.1) : {:f}\n", autorun.lowerCritical));
        write(std::format("Upper-tail critical value (alpha=0.1) : {:f}\n", autorun.upperCritical));
        const bool correlated = (autorun.r1 < autorun.lowerCritical) || (autorun.r1 > autorun.upperCritical);
        write(correlated ? "Lag-1 residuals appear to be correlated (i.e. persistent)\n" : "Lag-1 residuals do NOT appear to be correlated\n");
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Error variance and model selection
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (settings.standardDeviation) {
        write("\nError Variance and Standard Error of the Regression\n");
        write(std::format("S^2 : {:E}\n", m_Variance));
        write(std::format("S   : {:E}\n", std::sqrt(m_Variance)));
    }

    if (m_ModelSelection) {
        const ModelSelectionCriteria& criteria = *m_ModelSelection;
        write("\nMMRI (Alternative Measures of Model Fit)\n");
        write(std::format("Akaike Information Criterion           (AIC)  : {:02f}\n", criteria.AIC));
        if (criteria.correctedComputed) {
            write(std::format("Corrected Akaike Information Criterion (AICc) : {:02f}\n", criteria.AICc));
            write(std::format("Corrected Unbiased Akaike Criterion    (AICu) : {:02f}\n", criteria.AICu));
        } else {
            write("Corrected Akaike Information Criterion (AICc) : not computed\n");
            write("Corrected Unbiased Akaike Criterion    (AICu) : not computed\n");
        }
        write(std::format("Bayesian Information Criterion         (BIC)  : {:02f}\n", criteria.BIC));
        write(std::format("Hannan and Quinn's Criterion           (HQ)   : {:02f}\n", criteria.HQ));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter variance-covariance, standard errors and correlation
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (settings.standardError) {
        write("\nParameter Variance-Covariance\n");
        write("               ");
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            m_pParamGroup->GetParamPtr(entryParameter)->Write(pFile, WRITE_BNR);
            write(" ");
        }
        write("\n");

        for (int row = 0; row < numberOfParameters; row++) {
            m_pParamGroup->GetParamPtr(row)->Write(pFile, WRITE_BNR);
            for (int column = 0; column < numberOfParameters; column++) {
                const int i = includedParameter[row];
                const int j = includedParameter[column];
                write(((i >= 0) && (j >= 0)) ? std::format("{:+E}  ", m_Covariance[i][j]) : "not_computed    ");
            }
            write("\n");
        }

        write("\nParameter Standard Error\n");
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            m_pParamGroup->GetParamPtr(entryParameter)->Write(pFile, WRITE_BNR);
            const int i = includedParameter[entryParameter];
            write((i >= 0) ? std::format(" : {:E} \n", std::sqrt(m_Covariance[i][i])) : " : not_computed\n");
        }
    }

    if (settings.correlation) {
        const Matrix correlation = CorrelationMatrix(m_Covariance);
        write("\nParameter Correlation\n");
        write("               ");
        m_pParamGroup->Write(pFile, WRITE_BNR);
        write("\n");

        for (int row = 0; row < numberOfParameters; row++) {
            m_pParamGroup->GetParamPtr(row)->Write(pFile, WRITE_BNR);
            for (int column = 0; column < numberOfParameters; column++) {
                const int i = includedParameter[row];
                const int j = includedParameter[column];
                write(((i >= 0) && (j >= 0)) ? std::format("{:+6.3f}         ", correlation[i][j]) : "n/a            ");
            }
            write("\n");
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Confidence intervals (converted back from the transformed space of the parameters)
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_ConfidenceIntervals) {
        write(std::format("\nLinear Confidence Intervals ({:.2f}%)\n", settings.confidencePercent));
        write("Parameter      Lower Limit     Upper Limit\n");
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            ParameterABC* pParameter = m_pParamGroup->GetParamPtr(entryParameter);
            pParameter->Write(pFile, WRITE_TX_BNR);
            const int i = includedParameter[entryParameter];
            if (i >= 0) {
                const double lower = pParameter->ConvertOutVal(m_ConfidenceIntervals->lower[i]);
                const double upper = pParameter->ConvertOutVal(m_ConfidenceIntervals->upper[i]);
                write(std::format("{:+E}  {:+E}\n", lower, upper));
            } else {
                write("not_computed    not_computed\n");
            }
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Nonlinearity
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_Nonlinearity) {
        const NonlinearityMeasures& measures = *m_Nonlinearity;

        // Assessment of a measure against the thresholds
        const auto assessment = [&measures](double value) -> std::string {
            if (value > measures.nonlinearThreshold) { return "Assessment    : Non-Linear\n"; }
            if (value < measures.linearThreshold) { return "Assessment    : Linear\n"; }
            return "Assessment    : Uncertain\n";
        };

        write("\nNon-Linearity Measures\n");
        if (settings.beale) {
            write(std::format("Beale (N)     : {:E}\n", measures.beale));
            write(assessment(measures.beale));
        }
        if (settings.linssen) {
            if (settings.beale) { write("\n"); }
            write(std::format("Linssen (M^2) : {:E}\n", measures.linssen));
            write(assessment(measures.linssen));
        }
        write("\nThresholds for N and/or M^2\n");
        write(std::format("Non-linear : > {:E}\n", measures.nonlinearThreshold));
        write(std::format("Linear     : < {:E}\n", measures.linearThreshold));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Normal probability plot and sample statistics of the residuals
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_NormalPlot) {
        const NormalProbabilityPlot& plot = *m_NormalPlot;
        write("\nNormalized Residuals\n");
        write("r_expected      r_ordered\n");
        for (int entry = 0; entry < n; entry++) {
            write(std::format("{:+E}  {:+E}\n", plot.expectedResiduals[entry], plot.orderedResiduals[entry]));
        }

        const double criticalValue = GetCritValNormPPCC(n);
        const double correlation = std::sqrt(plot.correlationSquared);
        write("\nNormal probability correlation coefficient\n");
        write(std::format("R2N                  : {:6.4f}\n", plot.correlationSquared));
        write(std::format("RN                   : {:6.4f}\n", correlation));
        write(std::format("RN Critical Value    : {:6.4f}\n", criticalValue));
        write("Normality Assessment : ");
        write((criticalValue > correlation) ? "Residuals do NOT appear to be normally distributed\n" : "Residuals appear to be normally distributed\n");

        // Sample statistics of the residuals. CalcMedian() takes a modifiable array, so pass a copy.
        std::vector<double> ordered = plot.orderedResiduals;
        write("\nSample Statistics for Residuals\n");
        write(std::format("Minimum       : {:E}\n", ordered.front()));
        write(std::format("Maximum       : {:E}\n", ordered.back()));
        write(std::format("Mean          : {:E}\n", CalcMean(ordered.data(), n)));
        write(std::format("Median        : {:E}\n", CalcMedian(ordered.data(), n)));
        write(std::format("Std Deviation : {:E}\n", CalcStdDev(ordered.data(), n, CENTRAL_TEND_MEAN)));
        write(std::format("Skewness      : {:6.3f}\n", CalcSkewness(ordered.data(), n)));
        write(std::format("Kurtosis      : {:6.3f}\n", CalcKurtosis(ordered.data(), n)));
        write("(Skewness and Kurtosis should be close to 0 if residuals are normally distributed)\n");
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Influence of each observation
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_CooksDistance || m_Dfbetas) {
        write("\nMeasures of Observation Influence\n");
    }

    if (m_CooksDistance) {
        const CooksDistance& cooks = *m_CooksDistance;
        write("\nCook's D\n");
        write("Observation    Leverage   infl.?  Di         infl.?\n");
        for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            const int i = includedObservation[entryObservation];
            if (i < 0) { continue; }

            write(std::format("{:<12}  {:.2E}  ", m_pObsGroup->GetObsPtr(entryObservation)->GetName(), cooks.leverage[i]));
            write((std::abs(cooks.leverage[i]) > cooks.leverageThreshold) ? "yes     " : "no      ");
            write(std::format("{:.2E}  ", cooks.distance[i]));
            write((std::abs(cooks.distance[i]) > cooks.distanceThreshold) ? "yes\n" : "no\n");
        }

        write(std::format("\nNumber of influential Leverage : {}\n", cooks.numberHighLeverage));
        write(std::format("Number of influential Di       : {}\n", cooks.numberInfluential));
        write("\nThresholds for Cook's D\n");
        write(std::format("Di       > {:.2E}\n", cooks.distanceThreshold));
        write(std::format("Leverage > {:.2E}\n", cooks.leverageThreshold));
    }

    if (m_Dfbetas) {
        const Dfbetas& dfbetas = *m_Dfbetas;
        write("\nDFBETAS\n");
        write("Observation    ");
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            if (includedParameter[entryParameter] < 0) { continue; }
            m_pParamGroup->GetParamPtr(entryParameter)->Write(pFile, WRITE_BNR);
            write("infl.?  ");
        }
        write("\n");

        for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            const int i = includedObservation[entryObservation];
            if (i < 0) { continue; }

            write(std::format("{:<12}  ", m_pObsGroup->GetObsPtr(entryObservation)->GetName()));
            for (const double value : dfbetas.values[i]) {
                write(std::format("{:+.2E}     ", value));
                write((std::abs(value) > dfbetas.threshold) ? "yes     " : "no      ");
            }
            write("\n");
        }

        write(std::format("\nNumber of influential DFBETAS : {}\n", dfbetas.numberInfluential));
        write("\nThreshold for DFBETAS\n");
        write(std::format("|DFBETASij| > {:.2E}\n", dfbetas.threshold));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Sensitivities
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (m_Sensitivities) {
        const Sensitivities& sensitivities = *m_Sensitivities;

        // Writes one table of sensitivities, a row per included observation and a column per parameter
        const auto writeTable = [&](const Matrix& table) {
            write("Observation    ");
            m_pParamGroup->Write(pFile, WRITE_BNR);
            write("\n");
            for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
                const int i = includedObservation[entryObservation];
                if (i < 0) { continue; }

                write(std::format("{:<12}  ", m_pObsGroup->GetObsPtr(entryObservation)->GetName()));
                for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                    const int j = includedParameter[entryParameter];
                    write((j >= 0) ? std::format("{:+.5E}  ", table[i][j]) : "not_computed   ");
                }
                write("\n");
            }
        };

        write("\nParameter Sensitivities\n");
        write("\nDimensionless Scaled Sensitivities\n");
        writeTable(sensitivities.scaled);

        write("\n1-Percent Scaled Sensitivities\n");
        writeTable(sensitivities.onePercent);

        write("\nComposite Scaled Sensitivities\n");
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            m_pParamGroup->GetParamPtr(entryParameter)->Write(pFile, WRITE_BNR);
            const int j = includedParameter[entryParameter];
            write((j >= 0) ? std::format(" : {:E}\n", sensitivities.composite[j]) : " : not_computed\n");
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Matrices
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (settings.matrices) {
        write("\nMatrices\n");

        // The Jacobian is written without the observation weights, with zeros for held observations and parameters
        write("\nJacobian Matrix (note: includes Transformation, if applicable)\n");
        write("Observation    ");
        m_pParamGroup->Write(pFile, WRITE_BNR);
        write("\n");
        for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            Observation* pObservation = m_pObsGroup->GetObsPtr(entryObservation);
            const double weight = GetObsWeight(pObservation);
            write(std::format("{:<12}  ", pObservation->GetName()));
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                const bool included = !m_HeldObservations[entryObservation] && !m_HeldParameters[entryParameter] && (weight != 0.0);
                const double value = included ? m_Jacobian[entryObservation][entryParameter] / weight : 0.0;
                write(std::format("{:+E} ", value));
            }
            write("\n");
        }

        write("\nNormal Matrix\n");
        for (const std::vector<double>& row : m_Normal) {
            for (const double value : row) { write(std::format("{:+E}  ", value)); }
            write("\n");
        }

        if (m_InverseNormal) {
            write("\nInverse Normal Matrix\n");
            for (const std::vector<double>& row : *m_InverseNormal) {
                for (const double value : row) { write(std::format("{:+E}  ", value)); }
                write("\n");
            }
        }
    }
}

/**************************************************************************************************************************************************************
WriteFiniteDifferenceMetrics()

Writes the finite difference settings, the step used for each parameter, and the number of model solves made for each purpose.
**************************************************************************************************************************************************************/
void RegressionStatistics::WriteFiniteDifferenceMetrics(std::FILE* pFile) {

    if (m_Settings.noStatistics) {
        return;
    }

    // Name of the increment type
    std::string incrementType = "Range-Relative";
    if (m_Settings.incrementType == FD_VALUE_REL) { incrementType = "Value-Relative"; }
    else if (m_Settings.incrementType == FD_ABSOLUTE) { incrementType = "Absolute"; }
    else if (m_Settings.incrementType == FD_OPTIMAL) { incrementType = "Optimal"; }

    std::string text = "\nFinite Difference Metrics\n";
    text += "Difference Type    : Forward\n";
    text += std::format("Increment Type     : {}\n", incrementType);

    // Increment and the resulting step of each parameter
    text += "Finite Difference Increments and Steps\n";
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        const std::string name = m_pParamGroup->GetParamPtr(entryParameter)->GetName();
        const std::string increment = (m_Settings.incrementType == FD_OPTIMAL) ? "optimal" : std::format("{:f}", m_Settings.increments[entryParameter]);
        text += std::format("{:<12} : {} (step {:E})\n", name, increment, m_Steps[entryParameter]);
    }

    // Model solves
    text += std::format("Finite Difference Minimum Increment : {:E}\n", m_Settings.minimumIncrement);
    text += std::format("Jacobian Evals     : {}\n", m_JacobianSolves);
    text += std::format("Optimal Step Evals : {}\n", m_OptimalStepSolves);
    text += std::format("Statistics Evals   : {}\n", m_NonlinearitySolves);

    std::fputs(text.c_str(), pFile);
}


/**************************************************************************************************************************************************************
RegressionStatistics_Program()

Computes the regression statistics of the parameter values given in the input file. The primary worker runs the analysis; the other ranks solve the model.
**************************************************************************************************************************************************************/
void RegressionStatistics_Program([[maybe_unused]] int argC, [[maybe_unused]] StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (rank == 0) {
        // This is the primary worker. Run the analysis, which sends the model solves to the secondary workers.
        RegressionStatistics statistics;
        statistics.CalculateStatistics();

    } else {
        // This is a secondary worker. Configure from the primary worker, then solve the model until told to stop.
        ModelWorker worker = ModelWorker(true);
        worker.WorkMPI();
    }
}
