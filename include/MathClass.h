#ifndef MATH_CLASS_H
#define MATH_CLASS_H

// Include standard classes
#include <limits>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "ParameterGroup.h"
#include <ParameterABC.h>


void CalculateJacobianParameters(std::vector<double> currentValues, std::vector<double> lowerValues, std::vector<double> upperValues,
                                 double stepSize, double tol, int order, std::vector<std::vector<double>> &jacobianLocations,
                                 std::vector<bool> &lockedParameter);

void CalculateJacobian2(std::vector<double> currentValues, double currentObjective, std::vector<double> objectives, std::vector<std::vector<double>> jacobianLocations, int order,
                       std::vector<bool> &lockedParameter, std::vector<std::vector<double>>& jacobian);

std::vector<std::vector<double>> Tranpose(std::vector<std::vector<double>> inputMatrix);


/**************************************************************************************************************************************************************
Jacobian record

Holds one finite-difference Jacobian of the objective function: the point the derivatives are taken about, the perturbed samples, their objectives and the
resulting partial derivatives. The record is written as a human-readable table, one row per parameter, so that it can be checkpointed by an algorithm and
read back exactly, or written and read by a routine that calculates the Jacobian outside of an algorithm.

A record holds the samples only (before they are solved) or the samples with their results (once solved and differenced). Samples are stored per parameter
as the value of the perturbed parameter, in the layout created by CalculateJacobianParameters():
- A parameter locked before the samples were created has no samples.
- Forward and backward differences have one sample per parameter.
- Central differences have two samples per parameter: the lower then the upper.
The full sample is the base point with the perturbed parameter replaced by the stored value.

Example of a written record (forward differences, with results):

    BeginJacobian
    DerivativeType FirstForward
    StepSize 0.0125
    BaseObjective 12.5
    #Parameter  Locked  BasePoint  Perturbed  Objective  Derivative
    k1          no      0.5        0.50625    12.43      -11.2
    k2          yes     3.2        -          -          0
    EndJacobian

Values are written in their shortest round-trip form, and '-' marks a parameter without samples. Lines starting with '#' are column headings.
**************************************************************************************************************************************************************/
struct JacobianRecord {
    // Settings used to create the samples
    int derivativeType = FIRST_FORWARD;                                          // FIRST_FORWARD, FIRST_BACKWARD or FIRST_CENTRAL
    double stepSize = 0.0;                                                       // Perturbation step, as a fraction of the parameter value

    // Point the derivatives are taken about
    std::vector<std::string> parameterNames;                                     // Parameter names, in the order of every vector
    std::vector<double> basePoint;                                               // Parameter values (transformed) of the base point
    double baseObjective = std::numeric_limits<double>::infinity();             // Objective at the base point, infinite if not yet solved

    // Samples, one entry per parameter
    std::vector<bool> locked;                                                    // true if the parameter is locked out of the derivatives
    std::vector<std::vector<double>> perturbed;                                  // Perturbed parameter value of each sample (none, one or two)

    // Results, empty until the samples are solved
    std::vector<std::vector<double>> objectives;                                 // Objective of each sample, matching perturbed
    std::vector<double> derivatives;                                             // Partial derivative of the objective for each parameter

    // True once the samples are solved and differenced
    bool IsEvaluated() const { return !derivatives.empty(); }
};

// Input file name of a derivative type ("FirstForward", "FirstBackward", "FirstCentral"), and the type for a name
std::string_view DerivativeTypeName(int derivativeType);
std::optional<int> DerivativeTypeFromName(std::string_view name);

// Builds a record from samples in the layout created by CalculateJacobianParameters(), without a base point sample. If objectives and derivatives are given
// (in the layouts used by CalculateJacobian2()), the record holds the results as well.
JacobianRecord MakeJacobianRecord(const std::vector<std::string>& parameterNames, const std::vector<double>& basePoint, double baseObjective,
                                  double stepSize, int derivativeType, const std::vector<std::vector<double>>& samples, const std::vector<bool>& locked,
                                  const std::vector<double>& objectives = {}, const std::vector<double>& derivatives = {});

// Rebuilds the samples, and their objectives, in the layouts created by CalculateJacobianParameters() and solved for CalculateJacobian2()
std::vector<std::vector<double>> JacobianSampleLocations(const JacobianRecord& record);
std::vector<double> JacobianSampleObjectives(const JacobianRecord& record);

// Writes a record as Begin<sectionName> ... End<sectionName>
void WriteJacobianSection(std::ostream& out, const JacobianRecord& record, std::string_view sectionName);

// Reads the lines between Begin<sectionName> and End<sectionName>. Returns nothing if a line is malformed or the table is inconsistent.
std::optional<JacobianRecord> ReadJacobianSection(std::span<const std::string> lines);


/**************************************************************************************************************************************************************
Regression statistics

Functions used by the RegressionStatistics algorithm to compute statistics of a model about a set of parameter values. None of them run the model: the
algorithm solves the model and passes the results in.

Notation used throughout:
- n is the number of observations and p the number of parameters included in the statistics.
- J is the n x p Jacobian matrix of the transformed and weighted simulated observations, J[i][j] = d(simulated i) / d(parameter j). The weights are already
  part of J, so the normal matrix is simply J^T J.
- Residuals are transformed and weighted, measured - simulated, as squared by the WSSE objective function.
**************************************************************************************************************************************************************/

// A matrix stored as rows: matrix[row][column]
using Matrix = std::vector<std::vector<double>>;

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Finite differences
//---------------------------------------------------------------------------------------------------------------------------------------------------------

// Forward difference step of a parameter for the range-relative, value-relative and absolute increment types. The step is rounded so that value + step is
// exactly representable, which reduces round-off in the derivative.
double FiniteDifferenceStep(FiniteDiffIncType incrementType, double increment, double value, double lowerBound, double upperBound, double minimumIncrement);

// Rounds a step so that value + step is exactly representable (a technique from Numerical Recipes)
double RoundStepToValue(double value, double step);

// Search for the optimal finite difference step of one parameter (Yager, 2004, "Effects of Model Sensitivity and Nonlinearity on Nonlinear Regression of
// Ground-Water Flow", equations 4 and 5). Each round of the search needs the objective at value + step and value - step.
struct OptimalStepSearch {
    double value = 0.0;                                                          // Parameter value the step is found for
    double initialStep = 0.0;                                                    // First guess, also used whenever the search fails
    double step = 0.0;                                                           // Current step
    double change = 1.0;                                                         // Change in the step over the last round
    int rounds = 0;                                                              // Rounds completed
    bool finished = false;                                                       // true once the step is final
};

OptimalStepSearch StartOptimalStepSearch(double value);                         // Starts a search with the initial guess for the step
bool ContinueOptimalStepSearch(OptimalStepSearch& search);                      // true if another round is needed. Finishes the search otherwise.
void UpdateOptimalStepSearch(OptimalStepSearch& search, double baseObjective,   // Updates the step from the objectives of one round
                             double upperObjective, double lowerObjective);

// Jacobian of the simulated observations from the residuals at the base point and at each perturbed point (one perturbed point per parameter). Since a
// residual is measured - simulated, the change in the simulated value is the residual at the base point minus the residual at the perturbed point.
Matrix ForwardDifferenceJacobian(const std::vector<double>& baseResiduals, const std::vector<std::vector<double>>& perturbedResiduals,
                                 const std::vector<double>& steps);

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Insensitive observations and parameters
//---------------------------------------------------------------------------------------------------------------------------------------------------------

std::vector<bool> FindInsensitiveRows(const Matrix& jacobian);                  // Observations whose row of the Jacobian is ~0
std::vector<bool> FindInsensitiveColumns(const Matrix& jacobian);               // Parameters whose column of the Jacobian is ~0
bool IsCompletelyInsensitive(const Matrix& jacobian);                           // true if every entry of the Jacobian is ~0

// Copies of a matrix or vector without the rows, columns or entries flagged as held
Matrix RemoveHeldRowsAndColumns(const Matrix& matrix, const std::vector<bool>& heldRows, const std::vector<bool>& heldColumns);
std::vector<double> RemoveHeldEntries(const std::vector<double>& values, const std::vector<bool>& held);

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Matrix algebra
//---------------------------------------------------------------------------------------------------------------------------------------------------------

Matrix MultiplyMatrices(const Matrix& left, const Matrix& right);               // left x right
std::vector<double> MultiplyMatrixVector(const Matrix& matrix, const std::vector<double>& vector); // matrix x vector
std::optional<Matrix> InvertMatrix(const Matrix& matrix);                       // Inverse of a square matrix, or nothing if it is singular
Matrix NormalMatrix(const Matrix& jacobian);                                    // J^T J, also known as the Fisher information matrix
double Dot(const std::vector<double>& left, const std::vector<double>& right);  // Sum of the products of matching entries

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Parameter statistics
//---------------------------------------------------------------------------------------------------------------------------------------------------------

Matrix CovarianceMatrix(const Matrix& inverseNormal, double variance);           // variance * (J^T J)^-1
Matrix CorrelationMatrix(const Matrix& covariance);                              // covariance[i][j] / sqrt(covariance[i][i] * covariance[j][j])

// Linear confidence interval of each parameter, using Student's t-distribution
struct ConfidenceIntervals {
    std::vector<double> lower;                                                   // Lower limit of each parameter (transformed)
    std::vector<double> upper;                                                   // Upper limit of each parameter (transformed)
};
ConfidenceIntervals ParameterConfidenceIntervals(const std::vector<double>& estimates, const Matrix& covariance, int degreesOfFreedom,
                                                 double confidencePercent);

// Scaled sensitivities (Hill, 1998, "Methods and Guidelines for Effective Model Calibration", equations 9 to 11)
struct Sensitivities {
    Matrix scaled;                                                               // Dimensionless scaled sensitivities, n x p
    Matrix onePercent;                                                           // One-percent scaled sensitivities, n x p
    std::vector<double> composite;                                               // Composite scaled sensitivity of each parameter
};
Sensitivities ScaledSensitivities(const Matrix& jacobian, const Matrix& unweightedJacobian, const std::vector<double>& estimates);

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Fit of the model to the observations
//---------------------------------------------------------------------------------------------------------------------------------------------------------

double SumOfSquares(const std::vector<double>& values);                          // Sum of the squared values
double PearsonCorrelation(const std::vector<double>& x, const std::vector<double>& y); // Correlation coefficient of two equal-length series

// Alternative measures of model fit used for model selection
struct ModelSelectionCriteria {
    double AIC = 0.0;                                                            // Akaike information criterion
    double AICc = 0.0;                                                           // Corrected Akaike information criterion
    double AICu = 0.0;                                                           // Corrected unbiased Akaike criterion
    double BIC = 0.0;                                                            // Bayesian information criterion
    double HQ = 0.0;                                                             // Hannan and Quinn's criterion
    bool correctedComputed = false;                                              // false if there are too few degrees of freedom for AICc and AICu
};
ModelSelectionCriteria CalculateModelSelectionCriteria(double objective, int numberOfObservations, int numberOfParameters);

// Normal probability plot of the residuals (Hill, 1998, page 23)
struct NormalProbabilityPlot {
    std::vector<double> orderedResiduals;                                        // Residuals sorted from smallest to largest (y coordinates)
    std::vector<double> expectedResiduals;                                       // Expected standard normal order statistics (x coordinates)
    double correlationSquared = 0.0;                                             // R2N, the squared correlation of the two
};
NormalProbabilityPlot CalculateNormalProbabilityPlot(const std::vector<double>& residuals);

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Influence of each observation (Yager, 1998, "Detecting influential observations in non-linear regression modeling of groundwater flow", WRR 34)
//---------------------------------------------------------------------------------------------------------------------------------------------------------

Matrix HatMatrix(const Matrix& jacobian, const Matrix& inverseNormal);          // J (J^T J)^-1 J^T, n x n (Yager equation 6)
Matrix ChangeMatrix(const Matrix& jacobian, const Matrix& inverseNormal);       // (J^T J)^-1 J^T, p x n (Yager, after Belsley)

// Cook's D of each observation (Yager equation 5)
struct CooksDistance {
    std::vector<double> distance;                                                // Cook's D of each observation
    std::vector<double> leverage;                                                // Leverage of each observation (diagonal of the hat matrix)
    double distanceThreshold = 0.0;                                              // An observation is influential if its D is above this
    double leverageThreshold = 0.0;                                              // An observation has high leverage if it is above this (the average)
    int numberInfluential = 0;                                                   // Observations above the distance threshold
    int numberHighLeverage = 0;                                                  // Observations above the leverage threshold
};
CooksDistance CalculateCooksDistance(const std::vector<double>& residuals, const Matrix& hat, double variance, int numberOfParameters);

// DFBETAS of each observation and parameter (Yager equations 11 to 13)
struct Dfbetas {
    Matrix values;                                                               // DFBETAS, n x p
    double threshold = 0.0;                                                      // A value is influential if its magnitude is above this
    int numberInfluential = 0;                                                   // Observations influential for at least one parameter
};
Dfbetas CalculateDfbetas(const std::vector<double>& residuals, const Matrix& hat, const Matrix& change, double variance);

//---------------------------------------------------------------------------------------------------------------------------------------------------------
// Nonlinearity (Christensen and Cooley, 1999, "Evaluation of confidence intervals for a steady-state leaky aquifer model", AWR 22, equations 4 to 7, with
// the parameter sets of Cooley and Naff, 1990, TWRI 3-B4, equation 5.6-14)
//---------------------------------------------------------------------------------------------------------------------------------------------------------

// Parameter sets at which the model is solved for the Beale and Linssen measures: two per parameter, one either side of the estimates
Matrix NonlinearitySampleParameters(const std::vector<double>& estimates, const Matrix& covariance, double fStatistic);

struct NonlinearityMeasures {
    double beale = 0.0;                                                          // Beale's measure (N)
    double linssen = 0.0;                                                        // Linssen's measure (M^2)
    double nonlinearThreshold = 0.0;                                             // Above this the model is non-linear
    double linearThreshold = 0.0;                                                // Below this the model is effectively linear
};
NonlinearityMeasures CalculateNonlinearityMeasures(const Matrix& jacobian, const std::vector<double>& estimates, const std::vector<double>& simulated,
                                                   const Matrix& sampleParameters, const Matrix& sampleSimulated, double variance, double fStatistic);


#endif /* MATH_CLASS_H */
