#ifndef STATS_CLASS_H
#define STATS_CLASS_H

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


#endif /* STATS_CLASS_H */
