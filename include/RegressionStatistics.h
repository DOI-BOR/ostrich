/**************************************************************************************************************************************************************

Regression statistics evaluates a model about the parameter values given in the input file and reports the statistics of a weighted least-squares regression:
the fit to the observations, the parameter variance-covariance and confidence intervals, the sensitivity to each parameter, the influence of each observation,
and measures of nonlinearity. The statistics to report are chosen in the BeginMathAndStats block (and the optional BeginMoreStats block) of the input file.

The model is solved by the workers, which return the weighted residual of every observation (see Algorithm::SetResidualObjectives()). This class decides
which parameter sets to solve and collects the results; the Jacobian and every statistic are computed by the functions in MathClass.

**************************************************************************************************************************************************************/

#ifndef REGRESSION_STATISTICS_H
#define REGRESSION_STATISTICS_H

// Include the MPI library
#include <mpi.h>

// Include C++ classes
#include <cstdio>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "MathClass.h"
#include "ReadUtility.h"


/**************************************************************************************************************************************************************
Settings

Read from the BeginMathAndStats and BeginMoreStats blocks of the input file. The keywords are listed beside each setting.
**************************************************************************************************************************************************************/
struct RegressionStatisticsSettings {
    // Finite differences
    FiniteDiffIncType incrementType = FD_RANGE_REL;                              // DiffIncType: range-relative, value-relative, absolute or optimal
    std::vector<double> increments;                                              // DiffIncrement / DiffRelIncrement: one per parameter (default 0.001)
    double minimumIncrement = NEARLY_ZERO;                                       // DiffMinIncrement: smallest value-relative step

    // Statistics to report
    double confidencePercent = 95.0;                                             // CI_Pct: confidence level of the confidence intervals
    bool noStatistics = false;                                                   // NoStats: report nothing and solve nothing
    bool standardDeviation = false;                                              // StdDev: error variance and standard error of the regression
    bool standardError = false;                                                  // StdErr: parameter variance-covariance and standard errors
    bool correlation = false;                                                    // CorrCoeff: parameter correlation
    bool normalPlot = false;                                                     // NormPlot: normal probability plot of the residuals
    bool beale = false;                                                          // Beale: Beale's measure of nonlinearity
    bool linssen = false;                                                        // Linssen: Linssen's measure of nonlinearity
    bool cooksD = false;                                                         // CooksD: Cook's D influence of each observation
    bool dfbetas = false;                                                        // DFBETAS: DFBETAS influence of each observation
    bool matrices = false;                                                       // Matrices: the Jacobian, normal and inverse normal matrices
    bool confidenceIntervals = false;                                            // Confidence: linear confidence interval of each parameter
    bool sensitivities = false;                                                  // Sensitivity: scaled sensitivities
    bool runsTest = false;                                                       // RunsTest: runs test on the residuals
    bool autorunTest = false;                                                    // AutorunFunction: lag-1 autocorrelation of the residuals
    bool modelSelection = false;                                                 // MMRI: alternative measures of model fit

    // Treatment of insensitive parameters and observations
    bool holdInsensitiveParameters = true;                                       // Exclude/IncludeInsensitiveParameters
    bool holdInsensitiveObservations = true;                                     // Exclude/IncludeInsensitiveObservations
};

// Result of the runs test on the residuals (see RunsTest() in StatUtility)
struct RunsTestResult {
    bool success = false;                                                        // false if the test could not be computed
    int positive = 0;                                                            // Number of positive residuals (zero counts as positive)
    int negative = 0;                                                            // Number of negative residuals
    int runs = 0;                                                                // Number of runs of the same sign
    int lowerCritical = 0;                                                       // Lower-tail critical value (alpha = 0.1)
    int upperCritical = 0;                                                       // Upper-tail critical value (alpha = 0.1)
};

// Result of the autorun function test for lag-1 autocorrelation of the residuals (see AutorunFunctionTest() in StatUtility)
struct AutorunTestResult {
    double r1 = 0.0;                                                             // Lag-1 autorun function
    double variance = 0.0;                                                       // Variance of the lag-1 autorun function
    double approximateVariance = 0.0;                                            // Approximate lag-1 variance
    double median = 0.0;                                                         // Median residual
    int surpluses = 0;                                                           // Residuals above the median
    int deficits = 0;                                                            // Residuals at or below the median
    int surplusPairs = 0;                                                        // Lag-1 surplus pairs
    double lowerCritical = 0.0;                                                  // Lower-tail critical value (alpha = 0.1)
    double upperCritical = 0.0;                                                  // Upper-tail critical value (alpha = 0.1)
};


class RegressionStatistics : public Algorithm {
public:
    // Define constructors and destructors
    RegressionStatistics();
    ~RegressionStatistics() { DBG_PRINT("RegressionStatistics::DTOR"); }

    // Solve the model as needed, compute the statistics and write them to the output file and the console
    void CalculateStatistics();

private:
    // Settings from the input file
    RegressionStatisticsSettings m_Settings;
    void ReadSettingsBlock(ConfigFile& config, std::string_view beginToken, std::string_view endToken, bool isMathAndStats);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Model solves
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    Matrix SolveResiduals(const Matrix& parameterSets);                          // Solves each parameter set and returns the residuals of each
    std::vector<double> FindOptimalSteps();                                      // Finds the optimal finite difference step of each parameter
    void EvaluateJacobian();                                                     // Solves the base point and the perturbed points, and builds the Jacobian
    std::vector<double> ParameterSetFromIncluded(const std::vector<double>& includedValues); // Full parameter set from the values of included parameters

    // Number of model solves, by purpose
    int m_JacobianSolves = 0;                                                    // Base point and perturbed points of the Jacobian
    int m_OptimalStepSolves = 0;                                                 // Search for the optimal steps
    int m_NonlinearitySolves = 0;                                                // Parameter sets of the Beale and Linssen measures

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Results at the base point, for every observation and parameter
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    std::vector<double> m_Estimates;                                             // Parameter values (transformed) the statistics are computed about
    std::vector<double> m_Steps;                                                 // Finite difference step of each parameter
    std::vector<double> m_Residuals;                                             // Weighted residual of each observation
    std::vector<double> m_Simulated;                                             // Simulated value of each observation (unweighted)
    Matrix m_Jacobian;                                                           // Jacobian of the weighted simulated observations, all observations x all parameters
    double m_Objective = 0.0;                                                    // WSSE of all observations

    // Observations and parameters held out of the statistics because they are insensitive
    std::vector<bool> m_HeldObservations;
    std::vector<bool> m_HeldParameters;
    int m_NumHeldObservations = 0;
    int m_NumHeldParameters = 0;
    void FindInsensitiveTerms();                                                 // Flags the insensitive observations and parameters

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Statistics, computed over the included observations (n) and parameters (p)
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    void CalculateRegression();                                                  // Computes every requested statistic

    Matrix m_IncludedJacobian;                                                   // n x p Jacobian
    std::vector<double> m_IncludedResiduals;                                     // Residual of each included observation
    std::vector<double> m_IncludedEstimates;                                     // Estimate of each included parameter
    double m_AdjustedObjective = 0.0;                                            // WSSE of the included observations
    double m_Variance = 0.0;                                                     // Error variance, adjusted objective / (n - p)
    double m_WeightedRy = 0.0;                                                   // Correlation of the weighted measured and simulated values
    double m_RawRy = 0.0;                                                        // Correlation of the measured and simulated values

    Matrix m_Normal;                                                             // J^T J
    std::optional<Matrix> m_InverseNormal;                                       // (J^T J)^-1, absent if the normal matrix is singular
    Matrix m_Covariance;                                                         // Parameter variance-covariance, if the normal matrix was inverted

    std::optional<ConfidenceIntervals> m_ConfidenceIntervals;
    std::optional<Sensitivities> m_Sensitivities;
    std::optional<NormalProbabilityPlot> m_NormalPlot;
    std::optional<ModelSelectionCriteria> m_ModelSelection;
    std::optional<NonlinearityMeasures> m_Nonlinearity;
    std::optional<CooksDistance> m_CooksDistance;
    std::optional<Dfbetas> m_Dfbetas;
    std::optional<RunsTestResult> m_RunsTest;
    std::optional<AutorunTestResult> m_AutorunTest;

    void CalculateNonlinearity();                                                // Solves the nonlinearity parameter sets and computes Beale and Linssen

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Output
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    void WriteStatistics(std::FILE* pFile);                                      // Writes the statistics
    void WriteFiniteDifferenceMetrics(std::FILE* pFile);                         // Writes the finite difference settings and the number of model solves
};

void RegressionStatistics_Program(int argC, StringType argV[]);

#endif /* REGRESSION_STATISTICS_H */
