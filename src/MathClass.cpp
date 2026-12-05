#include "MathClass.h"

// Shared token and number parsing (SplitTokens, ParseDouble), used to read Jacobian records
#include "ReadUtility.h"

// Statistical distributions (StudentInvCDF, StdNormInvCDF) and the matrix inverse (MatInv), used by the regression statistics
#include "StatUtility.h"
#include "Utility.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>
#include "MathClass.h"

void FirstOrderBackwardDifference(double currentValue, double lowerValue, double stepSize, double &lowerAdjusted) {
    // todo: doc string

    // Calculate the adjustment from the current value
    double adjustment = currentValue * stepSize;

    // Calculate the lower bound value
    lowerAdjusted = currentValue - adjustment;

    if (lowerAdjusted < lowerValue) {
        lowerAdjusted = lowerValue;
    }
    
}

void FirstOrderForwardDifference(double currentValue, double upperValue, double stepSize, double &upperAdjusted) {
    // todo: doc string

    // Calculate the adjustment from the current value
    double adjustment = currentValue * stepSize;

    // Calculate the upper bound value
    upperAdjusted = currentValue + adjustment;

    if (upperAdjusted > upperValue) {
        upperAdjusted = upperValue;
    }

}

void FirstOrderCentralDifference(double currentValue, double lowerValue, double upperValue, double stepSize, double& lowerAdjusted, double& upperAdjusted) {
    // todo: doc string

    FirstOrderBackwardDifference(currentValue, lowerValue, stepSize, lowerAdjusted);
    FirstOrderForwardDifference(currentValue, upperValue, stepSize, upperAdjusted);
}

void EvaluateTolerance(double currentValue, double upperValue, double lowerValue, double &percentRange) {
    // todo: doc string

    percentRange = std::abs((upperValue - lowerValue) / currentValue);
}


std::vector<double> CreateParameterSet(std::vector<double> currentValues, double adjustedValue, int index) {
    // todo: doc string

    // Copy the current parameter vector
    std::vector<double> updatedParameterSet = currentValues;

    // Set the new parameter value into the vector
    updatedParameterSet[index] = adjustedValue;

    // Return to the calling function
    return updatedParameterSet;

}


std::vector<std::vector<double>> Tranpose(std::vector<std::vector<double>> inputMatrix) {
    // todo: doc string

    std::vector<std::vector<double>> outputMatrix(inputMatrix[0].size(), std::vector<double>(inputMatrix.size()));
    for (size_t i = 0; i < inputMatrix.size(); ++i)
        for (size_t j = 0; j < inputMatrix[0].size(); ++j)
            outputMatrix[j][i] = inputMatrix[i][j];

    return outputMatrix;

}

void CalculateJacobianParameters(std::vector<double> currentValues, std::vector<double> lowerValues, std::vector<double> upperValues, double stepSize, double tol, int order,
                                 std::vector<std::vector<double>> &jacobianLocations, std::vector<bool> &lockedParameter) {
    // todo: doc string

    // Loop on each parameter and perturb it
    if (order == FIRST_BACKWARD) {
        // First order backward difference
        for (int entryParameter = 0; entryParameter < currentValues.size(); entryParameter++) {
            double lowerAdjusted, percentRange;

            // Find the backward location
            FirstOrderBackwardDifference(currentValues[entryParameter], lowerValues[entryParameter], stepSize, lowerAdjusted);

            // Test against the tolerance
            EvaluateTolerance(currentValues[entryParameter], currentValues[entryParameter], lowerAdjusted, percentRange);

            // Determine action based on whether the tolerance is met
            if (percentRange >= tol){
                // Parameter is active. Set into the location vector.
                jacobianLocations.push_back(CreateParameterSet(currentValues, lowerAdjusted, entryParameter));
                lockedParameter.push_back(false);

            } else {
                // Lock the parameter
                // Create an empty vector to signify that the values aren't valid
                std::vector<double> placeholder = {};
                
                // Add values to the vectors
                jacobianLocations.push_back(placeholder);
                lockedParameter.push_back(true);
            }
        }

    } else if (order == FIRST_CENTRAL) {
        // First order central difference
        for (int entryParameter = 0; entryParameter < currentValues.size(); entryParameter++) {
            double lowerAdjusted, upperAdjusted, percentRange;

            // Find the backward and forward locations
            FirstOrderBackwardDifference(currentValues[entryParameter], lowerValues[entryParameter], stepSize, lowerAdjusted);
            FirstOrderForwardDifference(currentValues[entryParameter], upperValues[entryParameter], stepSize, upperAdjusted);

            // Calculate parameter range as a fraction of the current value
            EvaluateTolerance(currentValues[entryParameter], upperAdjusted, lowerAdjusted, percentRange);

            // If the parameter range is larger than the tolerance, compute the parameter. Otherwise lock the parameter from the calcuation
            if (percentRange >= tol) {
                // Construct the parameter sets
                jacobianLocations.push_back(CreateParameterSet(currentValues, lowerAdjusted, entryParameter));
                jacobianLocations.push_back(CreateParameterSet(currentValues, upperAdjusted, entryParameter));

                // Indicate that the parameter is unlocked
                lockedParameter.push_back(false);

            } else {
                // Indicate that the parameter is locked
                // Create an empty vector to signify that the values aren't valid
                std::vector<double> placeholder = {};

                // Add values to the vectors
                jacobianLocations.push_back(placeholder);
                lockedParameter.push_back(true);
            }
        }

    } else if (order == FIRST_FORWARD) {
        // First order forward difference
        for (int entryParameter = 0; entryParameter < currentValues.size(); entryParameter++) {
            double upperAdjusted, percentRange;

            // Find the forward location
            FirstOrderForwardDifference(currentValues[entryParameter], upperValues[entryParameter], stepSize, upperAdjusted);

            // Test against the tolerance
            EvaluateTolerance(currentValues[entryParameter], currentValues[entryParameter], upperAdjusted, percentRange);

            // Determine action based on whether the tolerance is met
            if (percentRange >= tol) {
                // Parameter is active. Set into the location vector.
                jacobianLocations.push_back(CreateParameterSet(currentValues, upperAdjusted, entryParameter));
                lockedParameter.push_back(false);

            } else {
                // Lock the parameter
                // Create an empty vector to signify that the values aren't valid
                std::vector<double> placeholder = {};

                // Add values to the vectors
                jacobianLocations.push_back(placeholder);
                lockedParameter.push_back(true);
            }
        }
    }

    // todo: add second order differences
}

void CalculateJacobian2(std::vector<double> currentValues, double currentObjective, std::vector<double> objectives, std::vector<std::vector<double>> jacobianLocations, int order, 
                        std::vector<bool> &lockedParameter, std::vector<std::vector<double>> &jacobian) {
    
    int indexPosition = 0;

    if (order == FIRST_BACKWARD) {
        // First order backward difference
        std::vector<double> functionDerivatives;

        for (int entryParameter = 0; entryParameter < lockedParameter.size(); entryParameter++) {
            // If the perturbation step is zero (e.g. parameter at its lower bound), lock the parameter to prevent division by zero
            if (!lockedParameter[entryParameter] && (currentValues[entryParameter] - jacobianLocations[indexPosition][entryParameter]) == 0) {
                lockedParameter[entryParameter] = true;
            }

            if (!lockedParameter[entryParameter]) {
                // Get the partial derivative of the parameter. Order is swapped to implicitly introduce the negative direction.
                double partialDerivatives = (objectives[indexPosition] - currentObjective) / (currentValues[entryParameter] - jacobianLocations[indexPosition][entryParameter]);

                // Add to the derivative vector
                functionDerivatives.push_back(partialDerivatives);

                // If gradietn is zero, lock the parameter
                if (partialDerivatives == 0) {
                    lockedParameter[entryParameter] = true;
                }

            } else {
                // Parameter is locked. Add a zero into the derivative vector as a placeholder
                functionDerivatives.push_back(0);
            }

            // Increment the index counter 
            indexPosition++;
        }

        // Append the function derivatives into the jacobian
        jacobian.push_back(functionDerivatives);

    } else if (order == FIRST_CENTRAL) {
        // First order central difference
        std::vector<double> functionDerivatives;

        for (int entryParameter = 0; entryParameter < lockedParameter.size(); entryParameter++) {
            // If the perturbation step is zero (e.g. lower and upper bounds are equal), lock the parameter to prevent division by zero
            if (!lockedParameter[entryParameter] && (jacobianLocations[indexPosition * 2 + 1][entryParameter] - jacobianLocations[indexPosition * 2][entryParameter]) == 0) {
                lockedParameter[entryParameter] = true;
            }

            if (!lockedParameter[entryParameter]) {
                // Get the partial derivative of the parameter
                double partialDerivatives = (objectives[indexPosition * 2 + 1] - objectives[indexPosition * 2] ) / 
                                            (jacobianLocations[indexPosition * 2 + 1][entryParameter] - jacobianLocations[indexPosition * 2][entryParameter]);

                // Add to the derivative vector
                functionDerivatives.push_back(partialDerivatives);

                // If gradietn is zero, lock the parameter
                if (partialDerivatives == 0) {
                    lockedParameter[entryParameter] = true;
                }

            } else {
                // Parameter is locked. Add a zero into the derivative vector as a placeholder
                functionDerivatives.push_back(0);
            }

            // Increment the index counter 
            indexPosition++;
        }

        // Append the function derivatives into the jacobian
        jacobian.push_back(functionDerivatives);

    } else if (order == FIRST_FORWARD) {
        // First order forward difference
        std::vector<double> functionDerivatives;

        for (int entryParameter = 0; entryParameter < lockedParameter.size(); entryParameter++) {
            // If the perturbation step is zero (e.g. parameter at its upper bound), lock the parameter to prevent division by zero
            if (!lockedParameter[entryParameter] && (jacobianLocations[indexPosition][entryParameter] - currentValues[entryParameter]) == 0) {
                lockedParameter[entryParameter] = true;
            }

            if (!lockedParameter[entryParameter]) {
                // Get the partial derivative of the parameter
                double partialDerivatives = (objectives[indexPosition] - currentObjective) / (jacobianLocations[indexPosition][entryParameter] - currentValues[entryParameter]);

                // Add to the derivative vector
                functionDerivatives.push_back(partialDerivatives);

                // If gradietn is zero, lock the parameter
                if (partialDerivatives == 0) {
                    lockedParameter[entryParameter] = true;
                }

            } else {
                // Parameter is locked. Add a zero into the derivative vector as a placeholder
                functionDerivatives.push_back(0);
            }

            // Increment the index counter 
            indexPosition++;
        }

        // Append the function derivatives into the jacobian
        jacobian.push_back(functionDerivatives);

    }
}


/**************************************************************************************************************************************************************
Jacobian record

Functions to build, write and read a JacobianRecord. See MathClass.h for the layout of the record and its written form.
**************************************************************************************************************************************************************/
namespace {

// Marks a parameter without samples in the written table
constexpr std::string_view kNoSample = "-";

/**************************************************************************************************************************************************************
SamplesPerParameter()

Returns the number of samples of an unlocked parameter for a derivative type: two for central differences, one otherwise.
**************************************************************************************************************************************************************/
std::size_t SamplesPerParameter(int derivativeType) {
    return derivativeType == FIRST_CENTRAL ? 2 : 1;
}

/**************************************************************************************************************************************************************
FormatValue()

Formats a value in its shortest round-trip form, so that reading it back gives exactly the value that was written.
**************************************************************************************************************************************************************/
std::string FormatValue(double value) {
    return std::format("{}", value);
}

} // namespace


/**************************************************************************************************************************************************************
DerivativeTypeName()

Returns the input file name of a derivative type. Unknown values are reported as "FirstForward", the default type.
**************************************************************************************************************************************************************/
std::string_view DerivativeTypeName(int derivativeType) {
    // Names match the values accepted for DerivativeType in the input file
    switch (derivativeType) {
        case FIRST_BACKWARD: return "FirstBackward";
        case FIRST_CENTRAL: return "FirstCentral";
        default: return "FirstForward";
    }
}

/**************************************************************************************************************************************************************
DerivativeTypeFromName()

Returns the derivative type for an input file name, or nothing if the name is not a derivative type.
**************************************************************************************************************************************************************/
std::optional<int> DerivativeTypeFromName(std::string_view name) {
    // Compare against each of the supported names
    if (name == "FirstForward") { return FIRST_FORWARD; }
    if (name == "FirstBackward") { return FIRST_BACKWARD; }
    if (name == "FirstCentral") { return FIRST_CENTRAL; }

    // The name is not a supported derivative type
    return std::nullopt;
}

/**************************************************************************************************************************************************************
MakeJacobianRecord()

Builds a record from samples in the layout created by CalculateJacobianParameters(), not including a sample at the base point. A parameter whose sample is
empty has no samples; otherwise it has one sample, or two for central differences. The perturbed value of each sample is the value of its parameter.

If objectives and derivatives are given, they must be in the layouts used by CalculateJacobian2(): one objective per sample (including the empty samples)
and one derivative per parameter. The locked flags should then be those after CalculateJacobian2(), which may lock further parameters.
**************************************************************************************************************************************************************/
JacobianRecord MakeJacobianRecord(const std::vector<std::string>& parameterNames, const std::vector<double>& basePoint, double baseObjective,
                                  double stepSize, int derivativeType, const std::vector<std::vector<double>>& samples, const std::vector<bool>& locked,
                                  const std::vector<double>& objectives, const std::vector<double>& derivatives) {

    // Settings and base point of the record
    JacobianRecord record;
    record.derivativeType = derivativeType;
    record.stepSize = stepSize;
    record.parameterNames = parameterNames;
    record.basePoint = basePoint;
    record.baseObjective = baseObjective;
    record.locked = locked;

    // Results are only stored when both are given
    const bool evaluated = !derivatives.empty();
    if (evaluated) {
        record.derivatives = derivatives;
    }

    // Walk the samples one parameter at a time
    std::size_t sampleIndex = 0;
    for (std::size_t entryParameter = 0; entryParameter < parameterNames.size(); entryParameter++) {
        std::vector<double> perturbed;
        std::vector<double> sampleObjectives;

        // An empty sample is the placeholder of a parameter locked when the samples were created
        const std::size_t count = (sampleIndex < samples.size() && !samples[sampleIndex].empty()) ? SamplesPerParameter(derivativeType) : 0;

        // Keep the perturbed value, and its objective, of each sample of the parameter
        for (std::size_t entrySample = 0; entrySample < count && sampleIndex + entrySample < samples.size(); entrySample++) {
            perturbed.push_back(samples[sampleIndex + entrySample][entryParameter]);
            if (evaluated && sampleIndex + entrySample < objectives.size()) {
                sampleObjectives.push_back(objectives[sampleIndex + entrySample]);
            }
        }

        // Move past the samples of the parameter. A placeholder still takes one position.
        sampleIndex += (count == 0) ? 1 : count;

        // Store the samples of the parameter
        record.perturbed.push_back(std::move(perturbed));
        if (evaluated) {
            record.objectives.push_back(std::move(sampleObjectives));
        }
    }

    // Return the record to the calling function
    return record;
}

/**************************************************************************************************************************************************************
JacobianSampleLocations()

Rebuilds the samples of a record in the layout created by CalculateJacobianParameters(): an empty sample for a parameter without samples, otherwise the base
point with the parameter replaced by each perturbed value.
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> JacobianSampleLocations(const JacobianRecord& record) {

    std::vector<std::vector<double>> samples;
    for (std::size_t entryParameter = 0; entryParameter < record.perturbed.size(); entryParameter++) {

        // A parameter without samples has an empty placeholder
        if (record.perturbed[entryParameter].empty()) {
            samples.emplace_back();
            continue;
        }

        // Each sample is the base point with the parameter perturbed
        for (double value : record.perturbed[entryParameter]) {
            samples.push_back(CreateParameterSet(record.basePoint, value, static_cast<int>(entryParameter)));
        }
    }

    // Return the samples to the calling function
    return samples;
}

/**************************************************************************************************************************************************************
JacobianSampleObjectives()

Rebuilds the objectives of the samples of a record, matching JacobianSampleLocations(). The placeholder of a parameter without samples has an infinite
objective, as given by Algorithm::ManageSingleObjectiveIterations().
**************************************************************************************************************************************************************/
std::vector<double> JacobianSampleObjectives(const JacobianRecord& record) {

    std::vector<double> objectives;
    for (std::size_t entryParameter = 0; entryParameter < record.perturbed.size(); entryParameter++) {

        // A parameter without samples has a placeholder that is not solved
        if (record.perturbed[entryParameter].empty()) {
            objectives.push_back(std::numeric_limits<double>::infinity());
            continue;
        }

        // Objective of each sample of the parameter
        for (std::size_t entrySample = 0; entrySample < record.perturbed[entryParameter].size(); entrySample++) {
            const bool known = entryParameter < record.objectives.size() && entrySample < record.objectives[entryParameter].size();
            objectives.push_back(known ? record.objectives[entryParameter][entrySample] : std::numeric_limits<double>::infinity());
        }
    }

    // Return the objectives to the calling function
    return objectives;
}

/**************************************************************************************************************************************************************
WriteJacobianSection()

Writes a record as a section named Begin<sectionName> ... End<sectionName>. The settings and base objective are written as keyword lines, followed by a
table with a heading line and one row per parameter. Columns are aligned for reading; the values are separated by whitespace.
**************************************************************************************************************************************************************/
void WriteJacobianSection(std::ostream& out, const JacobianRecord& record, std::string_view sectionName) {

    const bool central = record.derivativeType == FIRST_CENTRAL;
    const bool evaluated = record.IsEvaluated();

    // Column headings, which depend on the derivative type and whether results are held
    std::vector<std::vector<std::string>> rows;
    std::vector<std::string> heading = {"#Parameter", "Locked", "BasePoint"};
    if (central) {
        heading.insert(heading.end(), {"Lower"});
        if (evaluated) { heading.insert(heading.end(), {"ObjLower"}); }
        heading.insert(heading.end(), {"Upper"});
        if (evaluated) { heading.insert(heading.end(), {"ObjUpper"}); }
    } else {
        heading.insert(heading.end(), {"Perturbed"});
        if (evaluated) { heading.insert(heading.end(), {"Objective"}); }
    }
    if (evaluated) { heading.push_back("Derivative"); }
    rows.push_back(std::move(heading));

    // One row per parameter
    const std::size_t samplesPerParameter = SamplesPerParameter(record.derivativeType);
    for (std::size_t entryParameter = 0; entryParameter < record.parameterNames.size(); entryParameter++) {
        std::vector<std::string> row;
        row.push_back(record.parameterNames[entryParameter]);
        row.push_back(record.locked[entryParameter] ? "yes" : "no");
        row.push_back(FormatValue(record.basePoint[entryParameter]));

        // Each sample is written as its perturbed value, followed by its objective when results are held
        for (std::size_t entrySample = 0; entrySample < samplesPerParameter; entrySample++) {
            const bool hasSample = entrySample < record.perturbed[entryParameter].size();
            row.push_back(hasSample ? FormatValue(record.perturbed[entryParameter][entrySample]) : std::string(kNoSample));
            if (evaluated) {
                const bool hasObjective = hasSample && entrySample < record.objectives[entryParameter].size();
                row.push_back(hasObjective ? FormatValue(record.objectives[entryParameter][entrySample]) : std::string(kNoSample));
            }
        }

        // Partial derivative of the parameter
        if (evaluated) {
            row.push_back(FormatValue(record.derivatives[entryParameter]));
        }
        rows.push_back(std::move(row));
    }

    // Width of each column, so that the table lines up
    std::vector<std::size_t> widths(rows.front().size(), 0);
    for (const auto& row : rows) {
        for (std::size_t column = 0; column < row.size(); column++) {
            widths[column] = std::max(widths[column], row[column].size());
        }
    }

    // Write the section
    out << "Begin" << sectionName << '\n';
    out << "DerivativeType " << DerivativeTypeName(record.derivativeType) << '\n';
    out << "StepSize " << FormatValue(record.stepSize) << '\n';
    out << "BaseObjective " << FormatValue(record.baseObjective) << '\n';
    for (const auto& row : rows) {
        std::string line;
        for (std::size_t column = 0; column < row.size(); column++) {
            // Pad every column but the last, with two spaces between columns
            line += (column + 1 < row.size()) ? std::format("{:<{}}  ", row[column], widths[column]) : row[column];
        }
        out << line << '\n';
    }
    out << "End" << sectionName << '\n';
}

/**************************************************************************************************************************************************************
ReadJacobianSection()

Reads a record from the lines of a section written by WriteJacobianSection(), not including its Begin and End lines. Every row must have the columns of
the derivative type, either with or without results, and the same form as the other rows. Returns nothing if any line is malformed.
**************************************************************************************************************************************************************/
std::optional<JacobianRecord> ReadJacobianSection(std::span<const std::string> lines) {

    JacobianRecord record;
    bool hasType = false;
    std::optional<bool> evaluated;                                                   // Set by the first row
    std::vector<std::vector<std::string>> rows;

    // Read the keyword lines, and keep the rows of the table for once the derivative type is known
    for (const std::string& line : lines) {
        const std::vector<std::string> tokens = SplitTokens(line);

        // Skip blank lines and column headings
        if (tokens.empty() || tokens[0].starts_with('#')) { continue; }

        // A row of the table has at least four columns, so a keyword line (two tokens) cannot be mistaken for a parameter with the same name
        if (tokens.size() != 2) {
            rows.push_back(tokens);

        } else if (tokens[0] == "DerivativeType") {
            // Derivative type, by name
            const std::optional<int> type = DerivativeTypeFromName(tokens[1]);
            if (!type) { return std::nullopt; }
            record.derivativeType = *type;
            hasType = true;

        } else if (tokens[0] == "StepSize" || tokens[0] == "BaseObjective") {
            // Single number settings
            const std::optional<double> value = ParseDouble(tokens[1]);
            if (!value) { return std::nullopt; }
            (tokens[0] == "StepSize" ? record.stepSize : record.baseObjective) = *value;

        } else {
            // Unknown keyword
            return std::nullopt;
        }
    }

    // The derivative type gives the columns of the table
    if (!hasType || rows.empty()) { return std::nullopt; }
    const std::size_t samplesPerParameter = SamplesPerParameter(record.derivativeType);
    const std::size_t columnsSamples = 3 + samplesPerParameter;                      // Name, locked, base point, samples
    const std::size_t columnsEvaluated = 3 + 2 * samplesPerParameter + 1;            // Name, locked, base point, samples with objectives, derivative

    for (const auto& row : rows) {
        // The row must have the columns of one form, the same form as the rows before it
        const bool rowEvaluated = row.size() == columnsEvaluated;
        if (!rowEvaluated && row.size() != columnsSamples) { return std::nullopt; }
        if (evaluated && *evaluated != rowEvaluated) { return std::nullopt; }
        evaluated = rowEvaluated;

        // Name, locked flag and base point value
        if (row[1] != "yes" && row[1] != "no") { return std::nullopt; }
        const std::optional<double> base = ParseDouble(row[2]);
        if (!base) { return std::nullopt; }
        record.parameterNames.push_back(row[0]);
        record.locked.push_back(row[1] == "yes");
        record.basePoint.push_back(*base);

        // Samples, each followed by its objective when results are held. A parameter either has all of its samples or none.
        const std::size_t step = rowEvaluated ? 2 : 1;
        const bool hasSamples = row[3] != kNoSample;
        std::vector<double> perturbed;
        std::vector<double> objectives;
        for (std::size_t entrySample = 0; entrySample < samplesPerParameter; entrySample++) {
            const std::string& valueText = row[3 + entrySample * step];

            // Without samples, every sample column is the marker
            if (!hasSamples) {
                if (valueText != kNoSample || (rowEvaluated && row[4 + entrySample * step] != kNoSample)) { return std::nullopt; }
                continue;
            }

            // Perturbed value of the sample
            const std::optional<double> value = ParseDouble(valueText);
            if (!value) { return std::nullopt; }
            perturbed.push_back(*value);

            // Objective of the sample
            if (rowEvaluated) {
                const std::optional<double> objective = ParseDouble(row[4 + entrySample * step]);
                if (!objective) { return std::nullopt; }
                objectives.push_back(*objective);
            }
        }
        record.perturbed.push_back(std::move(perturbed));

        // Results of the parameter
        if (rowEvaluated) {
            const std::optional<double> derivative = ParseDouble(row.back());
            if (!derivative) { return std::nullopt; }
            record.objectives.push_back(std::move(objectives));
            record.derivatives.push_back(*derivative);
        }
    }

    // Return the record to the calling function
    return record;
}


/**************************************************************************************************************************************************************
Regression statistics

See MathClass.h for the notation. Each function is a direct translation of the equations it cites, kept in the same form as the publication where practical.
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
RoundStepToValue()

Returns the step rounded so that value + step is exactly representable. The derivative then divides by the step that was actually applied to the parameter,
which removes one source of round-off error (Numerical Recipes, section 5.7).
**************************************************************************************************************************************************************/
double RoundStepToValue(double value, double step) {
    const double perturbedValue = value + step;
    return perturbedValue - value;
}

/**************************************************************************************************************************************************************
FiniteDifferenceStep()

Returns the forward difference step of a parameter for the range-relative, value-relative and absolute increment types:
- Range-relative: increment x (upper bound - lower bound).
- Value-relative: increment x |value|, but never less than the minimum increment.
- Absolute:       the increment itself.
The optimal increment type is found with the OptimalStepSearch functions instead; it is treated as range-relative here.
**************************************************************************************************************************************************************/
double FiniteDifferenceStep(FiniteDiffIncType incrementType, double increment, double value, double lowerBound, double upperBound, double minimumIncrement) {

    double step = 0.0;
    if (incrementType == FD_VALUE_REL) {
        step = (std::max)(std::abs(increment * value), minimumIncrement);   // parentheses guard against the Windows max() macro
    } else if (incrementType == FD_ABSOLUTE) {
        step = std::abs(increment);
    } else {
        step = std::abs(increment * (upperBound - lowerBound));
    }

    return RoundStepToValue(value, step);
}

/**************************************************************************************************************************************************************
Optimal step search

Finds the optimal forward difference step of one parameter with equations 4 and 5 of Yager (2004). Each round evaluates the objective either side of the
parameter value, estimates the curvature of the objective, and revises the step:

    curvature = (F(value + step) - 2 F(value) + F(value - step)) / step^2
    step      = sqrt(|4 eps F(value) / curvature|),   with eps = 1E-6

The search stops when the step changes by no more than eps between rounds. If the curvature cannot be used, or the search has not settled after five rounds,
the initial guess of 2 sqrt(eps) |value| is used.
**************************************************************************************************************************************************************/
namespace {
constexpr double kOptimalStepEpsilon = 1E-6;                                     // Relative precision of the objective function assumed by Yager (2004)
constexpr int kOptimalStepMaximumRounds = 5;                                     // Rounds before the search falls back to the initial guess
}

// Starts a search with the initial guess for the step
OptimalStepSearch StartOptimalStepSearch(double value) {
    OptimalStepSearch search;
    search.value = value;
    search.initialStep = 2.0 * std::sqrt(kOptimalStepEpsilon) * std::abs(value);
    search.step = search.initialStep;
    return search;
}

// Returns true if another round is needed. Otherwise the search is finished, falling back to the initial guess if it did not settle in time.
bool ContinueOptimalStepSearch(OptimalStepSearch& search) {

    // A finished search needs no more rounds
    if (search.finished) { return false; }

    // The step has settled
    if (search.change <= kOptimalStepEpsilon) {
        search.finished = true;
        return false;
    }

    // The step has not settled in the rounds allowed, so use the initial guess
    if (search.rounds >= kOptimalStepMaximumRounds) {
        search.step = search.initialStep;
        search.finished = true;
        return false;
    }

    // Evaluate the objective at value + step and value - step, then call UpdateOptimalStepSearch()
    return true;
}

// Revises the step from the objectives of one round, falling back to the initial guess if the curvature cannot be used
void UpdateOptimalStepSearch(OptimalStepSearch& search, double baseObjective, double upperObjective, double lowerObjective) {

    search.rounds++;

    // Curvature of the objective about the parameter value
    const double curvature = (upperObjective - 2.0 * baseObjective + lowerObjective) / (search.step * search.step);
    if (curvature == 0.0) {
        search.step = search.initialStep;
        search.finished = true;
        return;
    }

    // The step that balances truncation and round-off error
    const double squaredStep = (4.0 * kOptimalStepEpsilon * baseObjective) / curvature;
    if (squaredStep <= 0.0) {
        search.step = search.initialStep;
        search.finished = true;
        return;
    }

    // Revise the step and remember how much it changed
    const double revisedStep = std::sqrt(std::abs(squaredStep));
    search.change = std::abs(revisedStep - search.step);
    search.step = revisedStep;
}

/**************************************************************************************************************************************************************
ForwardDifferenceJacobian()

Returns the n x p Jacobian of the simulated observations. Column j is computed from the residuals at the point where parameter j was perturbed by steps[j]:

    J[i][j] = (simulated_i(perturbed) - simulated_i(base)) / step_j = (residual_i(base) - residual_i(perturbed)) / step_j

because residual = measured - simulated and the measured value does not change. A parameter with a step of zero could not be perturbed, so its column is left
as zeros and the parameter is found to be insensitive.
**************************************************************************************************************************************************************/
Matrix ForwardDifferenceJacobian(const std::vector<double>& baseResiduals, const std::vector<std::vector<double>>& perturbedResiduals,
                                 const std::vector<double>& steps) {

    const std::size_t numberOfObservations = baseResiduals.size();
    const std::size_t numberOfParameters = steps.size();

    Matrix jacobian(numberOfObservations, std::vector<double>(numberOfParameters, 0.0));
    for (std::size_t parameter = 0; parameter < numberOfParameters; parameter++) {
        if (steps[parameter] == 0.0) { continue; }

        for (std::size_t observation = 0; observation < numberOfObservations; observation++) {
            const double changeInSimulated = baseResiduals[observation] - perturbedResiduals[parameter][observation];
            jacobian[observation][parameter] = changeInSimulated / steps[parameter];
        }
    }
    return jacobian;
}

/**************************************************************************************************************************************************************
Insensitive observations and parameters

An observation (row) or parameter (column) is insensitive if the sum of the magnitudes of its Jacobian entries is no more than NEARLY_ZERO. Insensitive
observations and parameters can be held out of the statistics, since they would make the normal matrix singular.
**************************************************************************************************************************************************************/
std::vector<bool> FindInsensitiveRows(const Matrix& jacobian) {

    std::vector<bool> insensitive;
    for (const std::vector<double>& row : jacobian) {
        double sum = 0.0;
        for (const double entry : row) { sum += std::abs(entry); }
        insensitive.push_back(sum <= NEARLY_ZERO);
    }
    return insensitive;
}

std::vector<bool> FindInsensitiveColumns(const Matrix& jacobian) {

    const std::size_t numberOfColumns = jacobian.empty() ? 0 : jacobian[0].size();
    std::vector<bool> insensitive;
    for (std::size_t column = 0; column < numberOfColumns; column++) {
        double sum = 0.0;
        for (const std::vector<double>& row : jacobian) { sum += std::abs(row[column]); }
        insensitive.push_back(sum <= NEARLY_ZERO);
    }
    return insensitive;
}

bool IsCompletelyInsensitive(const Matrix& jacobian) {

    double sum = 0.0;
    for (const std::vector<double>& row : jacobian) {
        for (const double entry : row) { sum += std::abs(entry); }
    }
    return sum <= NEARLY_ZERO;
}

// Returns a copy of the matrix without the held rows and columns
Matrix RemoveHeldRowsAndColumns(const Matrix& matrix, const std::vector<bool>& heldRows, const std::vector<bool>& heldColumns) {

    Matrix reduced;
    for (std::size_t row = 0; row < matrix.size(); row++) {
        if (heldRows[row]) { continue; }
        reduced.push_back(RemoveHeldEntries(matrix[row], heldColumns));
    }
    return reduced;
}

// Returns a copy of the vector without the held entries
std::vector<double> RemoveHeldEntries(const std::vector<double>& values, const std::vector<bool>& held) {

    std::vector<double> reduced;
    for (std::size_t entry = 0; entry < values.size(); entry++) {
        if (!held[entry]) { reduced.push_back(values[entry]); }
    }
    return reduced;
}

/**************************************************************************************************************************************************************
Matrix algebra
**************************************************************************************************************************************************************/

// Returns left x right. The number of columns of left must equal the number of rows of right.
Matrix MultiplyMatrices(const Matrix& left, const Matrix& right) {

    const std::size_t rows = left.size();
    const std::size_t inner = right.size();
    const std::size_t columns = right.empty() ? 0 : right[0].size();

    Matrix product(rows, std::vector<double>(columns, 0.0));
    for (std::size_t row = 0; row < rows; row++) {
        for (std::size_t column = 0; column < columns; column++) {
            double sum = 0.0;
            for (std::size_t k = 0; k < inner; k++) { sum += left[row][k] * right[k][column]; }
            product[row][column] = sum;
        }
    }
    return product;
}

// Returns matrix x vector
std::vector<double> MultiplyMatrixVector(const Matrix& matrix, const std::vector<double>& vector) {

    std::vector<double> product;
    for (const std::vector<double>& row : matrix) { product.push_back(Dot(row, vector)); }
    return product;
}

// Returns the sum of the products of matching entries
double Dot(const std::vector<double>& left, const std::vector<double>& right) {
    return std::inner_product(left.begin(), left.end(), right.begin(), 0.0);
}

/**************************************************************************************************************************************************************
InvertMatrix()

Returns the inverse of a square matrix, or nothing if the matrix is singular. The inversion is done by the existing MatInv() of Utility, so that the results
match the rest of OSTRICH; this function only converts between the vector and pointer layouts.
**************************************************************************************************************************************************************/
std::optional<Matrix> InvertMatrix(const Matrix& matrix) {

    const int size = static_cast<int>(matrix.size());
    if (size == 0) { return std::nullopt; }

    // MatInv() works on arrays of row pointers. The input is copied since MatInv() does not take const rows.
    Matrix input = matrix;
    Matrix inverse(size, std::vector<double>(size, 0.0));
    std::vector<double*> inputRows;
    std::vector<double*> inverseRows;
    for (int row = 0; row < size; row++) {
        inputRows.push_back(input[row].data());
        inverseRows.push_back(inverse[row].data());
    }

    if (!MatInv(inputRows.data(), inverseRows.data(), size)) { return std::nullopt; }
    return inverse;
}

// Returns J^T J. The observation weights are part of J, so this is the weighted normal matrix J^T Q J.
Matrix NormalMatrix(const Matrix& jacobian) {
    return MultiplyMatrices(Tranpose(jacobian), jacobian);
}

/**************************************************************************************************************************************************************
Parameter statistics
**************************************************************************************************************************************************************/

// Returns the parameter variance-covariance matrix, variance x (J^T J)^-1
Matrix CovarianceMatrix(const Matrix& inverseNormal, double variance) {

    Matrix covariance = inverseNormal;
    for (std::vector<double>& row : covariance) {
        for (double& entry : row) { entry *= variance; }
    }
    return covariance;
}

// Returns the parameter correlation matrix
Matrix CorrelationMatrix(const Matrix& covariance) {

    const std::size_t size = covariance.size();
    Matrix correlation(size, std::vector<double>(size, 0.0));
    for (std::size_t i = 0; i < size; i++) {
        for (std::size_t j = 0; j < size; j++) {
            correlation[i][j] = covariance[i][j] / std::sqrt(covariance[i][i] * covariance[j][j]);
        }
    }
    return correlation;
}

/**************************************************************************************************************************************************************
ParameterConfidenceIntervals()

Returns the linear confidence interval of each parameter: estimate +/- t x standard error, where t is the two-sided Student's t value for the confidence
percentage and the degrees of freedom (n - p).
**************************************************************************************************************************************************************/
ConfidenceIntervals ParameterConfidenceIntervals(const std::vector<double>& estimates, const Matrix& covariance, int degreesOfFreedom,
                                                 double confidencePercent) {

    // Two-sided t value, e.g. the 97.5th percentile for a 95% interval
    const double alpha = 1.0 - (confidencePercent / 100.0);
    const double tStatistic = StudentInvCDF(degreesOfFreedom, 1.0 - (alpha / 2.0));

    ConfidenceIntervals intervals;
    for (std::size_t parameter = 0; parameter < estimates.size(); parameter++) {
        const double standardError = std::sqrt(covariance[parameter][parameter]);
        intervals.lower.push_back(estimates[parameter] - tStatistic * standardError);
        intervals.upper.push_back(estimates[parameter] + tStatistic * standardError);
    }
    return intervals;
}

/**************************************************************************************************************************************************************
ScaledSensitivities()

Returns the sensitivities of Hill (1998), pages 14 to 16:
- Dimensionless scaled sensitivity (equation 9): J[i][j] x b_j, using the weighted Jacobian.
- Composite scaled sensitivity (equation 10): sqrt(sum over i of scaled[i][j]^2 / n).
- One-percent scaled sensitivity (equation 11): J_unweighted[i][j] x b_j / 100.
where b_j is the estimate of parameter j.
**************************************************************************************************************************************************************/
Sensitivities ScaledSensitivities(const Matrix& jacobian, const Matrix& unweightedJacobian, const std::vector<double>& estimates) {

    const std::size_t numberOfObservations = jacobian.size();
    const std::size_t numberOfParameters = estimates.size();

    Sensitivities sensitivities;
    sensitivities.scaled = Matrix(numberOfObservations, std::vector<double>(numberOfParameters, 0.0));
    sensitivities.onePercent = Matrix(numberOfObservations, std::vector<double>(numberOfParameters, 0.0));
    sensitivities.composite = std::vector<double>(numberOfParameters, 0.0);

    for (std::size_t observation = 0; observation < numberOfObservations; observation++) {
        for (std::size_t parameter = 0; parameter < numberOfParameters; parameter++) {
            sensitivities.scaled[observation][parameter] = jacobian[observation][parameter] * estimates[parameter];
            sensitivities.onePercent[observation][parameter] = unweightedJacobian[observation][parameter] * estimates[parameter] / 100.0;
        }
    }

    for (std::size_t parameter = 0; parameter < numberOfParameters; parameter++) {
        double sum = 0.0;
        for (std::size_t observation = 0; observation < numberOfObservations; observation++) {
            sum += sensitivities.scaled[observation][parameter] * sensitivities.scaled[observation][parameter];
        }
        sensitivities.composite[parameter] = std::sqrt(sum / static_cast<double>(numberOfObservations));
    }
    return sensitivities;
}

/**************************************************************************************************************************************************************
Fit of the model to the observations
**************************************************************************************************************************************************************/

// Returns the sum of the squared values
double SumOfSquares(const std::vector<double>& values) {
    return Dot(values, values);
}

// Returns the correlation coefficient of two equal-length series (Hill, 1998, equation 18, equivalent to Rxy of Draper and Smith)
double PearsonCorrelation(const std::vector<double>& x, const std::vector<double>& y) {

    const double count = static_cast<double>(x.size());
    const double meanX = std::accumulate(x.begin(), x.end(), 0.0) / count;
    const double meanY = std::accumulate(y.begin(), y.end(), 0.0) / count;

    double sumXY = 0.0;
    double sumXX = 0.0;
    double sumYY = 0.0;
    for (std::size_t i = 0; i < x.size(); i++) {
        sumXY += (x[i] - meanX) * (y[i] - meanY);
        sumXX += (x[i] - meanX) * (x[i] - meanX);
        sumYY += (y[i] - meanY) * (y[i] - meanY);
    }
    return sumXY / std::sqrt(sumXX * sumYY);
}

/**************************************************************************************************************************************************************
CalculateModelSelectionCriteria()

Returns the alternative measures of model fit, with s^2 = objective / n and k = p + 1. AICc and AICu need n - k - 1 > 0.
**************************************************************************************************************************************************************/
ModelSelectionCriteria CalculateModelSelectionCriteria(double objective, int numberOfObservations, int numberOfParameters) {

    const double n = static_cast<double>(numberOfObservations);
    const double k = static_cast<double>(numberOfParameters + 1);
    const double logVariance = std::log(objective / n);

    ModelSelectionCriteria criteria;
    criteria.AIC = n * logVariance + 2.0 * k;
    criteria.BIC = n * logVariance + k * std::log(n);
    criteria.HQ = n * logVariance + 2.0 * k * std::log(std::log(n));

    // The corrected criteria need at least one spare degree of freedom
    if ((numberOfObservations - (numberOfParameters + 1) - 1) > 0) {
        const double correction = (2.0 * k * (k + 1.0)) / (n - k - 1.0);
        criteria.AICc = n * logVariance + 2.0 * k + correction;
        criteria.AICu = n * std::log(objective / (n - k)) + 2.0 * k + correction;
        criteria.correctedComputed = true;
    }
    return criteria;
}

/**************************************************************************************************************************************************************
CalculateNormalProbabilityPlot()

Returns the normal probability plot of the residuals. The expected standard normal order statistics use the approximation of Snedecor and Cochran,
(i - 0.375) / (n + 0.25) for i = 1..n. R2N is equation 5 of Hill (1998, page 23):

    R2N = [sum (e_i - mean e) tau_i]^2 / ([sum (e_i - mean e)^2] [sum tau_i^2])

where e are the ordered residuals and tau the expected order statistics.
**************************************************************************************************************************************************************/
NormalProbabilityPlot CalculateNormalProbabilityPlot(const std::vector<double>& residuals) {

    const double n = static_cast<double>(residuals.size());

    NormalProbabilityPlot plot;
    plot.orderedResiduals = residuals;
    std::ranges::sort(plot.orderedResiduals);

    // Expected value of each standard normal order statistic
    for (std::size_t i = 0; i < residuals.size(); i++) {
        const double probability = (static_cast<double>(i + 1) - 0.375) / (n + 0.25);
        plot.expectedResiduals.push_back(StdNormInvCDF(probability));
    }

    // Equation 5 of Hill (1998)
    const double meanResidual = std::accumulate(residuals.begin(), residuals.end(), 0.0) / n;
    double numerator = 0.0;
    double sumDeviations = 0.0;
    double sumExpected = 0.0;
    for (std::size_t i = 0; i < residuals.size(); i++) {
        const double deviation = plot.orderedResiduals[i] - meanResidual;
        numerator += deviation * plot.expectedResiduals[i];
        sumDeviations += deviation * deviation;
        sumExpected += plot.expectedResiduals[i] * plot.expectedResiduals[i];
    }
    plot.correlationSquared = (numerator * numerator) / (sumDeviations * sumExpected);
    return plot;
}

/**************************************************************************************************************************************************************
Influence of each observation
**************************************************************************************************************************************************************/

// Returns the hat matrix, J (J^T J)^-1 J^T (Yager equation 6)
Matrix HatMatrix(const Matrix& jacobian, const Matrix& inverseNormal) {
    return MultiplyMatrices(MultiplyMatrices(jacobian, inverseNormal), Tranpose(jacobian));
}

// Returns the change matrix, (J^T J)^-1 J^T (Yager, after Belsley, "Regression Diagnostics", equation 2.3)
Matrix ChangeMatrix(const Matrix& jacobian, const Matrix& inverseNormal) {
    return MultiplyMatrices(inverseNormal, Tranpose(jacobian));
}

/**************************************************************************************************************************************************************
CalculateCooksDistance()

Returns Cook's D of each observation (Yager equation 5):

    D_i = e_i^2 h_ii / (p s^2 (1 - h_ii)^2)

where e_i is the residual, h_ii the leverage (diagonal of the hat matrix) and s^2 the error variance. An observation is influential if D_i > 4 / n, and has
high leverage if h_ii is above the average leverage.
**************************************************************************************************************************************************************/
CooksDistance CalculateCooksDistance(const std::vector<double>& residuals, const Matrix& hat, double variance, int numberOfParameters) {

    const std::size_t numberOfObservations = residuals.size();
    const double p = static_cast<double>(numberOfParameters);

    CooksDistance cooks;
    for (std::size_t i = 0; i < numberOfObservations; i++) {
        const double leverage = hat[i][i];
        const double numerator = residuals[i] * residuals[i] * leverage;
        const double denominator = p * variance * (1.0 - leverage) * (1.0 - leverage);
        cooks.distance.push_back(numerator / denominator);
        cooks.leverage.push_back(leverage);
    }

    // Thresholds
    cooks.leverageThreshold = std::accumulate(cooks.leverage.begin(), cooks.leverage.end(), 0.0) / static_cast<double>(numberOfObservations);
    cooks.distanceThreshold = 4.0 / static_cast<double>(numberOfObservations);

    // Count the influential observations
    for (std::size_t i = 0; i < numberOfObservations; i++) {
        if (std::abs(cooks.distance[i]) > cooks.distanceThreshold) { cooks.numberInfluential++; }
        if (std::abs(cooks.leverage[i]) > cooks.leverageThreshold) { cooks.numberHighLeverage++; }
    }
    return cooks;
}

/**************************************************************************************************************************************************************
CalculateDfbetas()

Returns DFBETAS for each observation i and parameter j (Yager equations 11 to 13):

    s_(i)^2      = ((n - p) s^2 - e_i^2 / (1 - h_ii)) / (n - p - 1)       error variance without observation i
    DFBETAS_ij   = (C_ji / sqrt(sum over k of C_jk^2)) x (e_i / (s_(i) (1 - h_ii)))

where C is the change matrix. A value is influential if its magnitude is above 2 / sqrt(n).
**************************************************************************************************************************************************************/
Dfbetas CalculateDfbetas(const std::vector<double>& residuals, const Matrix& hat, const Matrix& change, double variance) {

    const std::size_t numberOfObservations = residuals.size();
    const std::size_t numberOfParameters = change.size();
    const double n = static_cast<double>(numberOfObservations);
    const double p = static_cast<double>(numberOfParameters);

    // Length of each row of the change matrix, which does not depend on the observation
    std::vector<double> changeRowLength;
    for (const std::vector<double>& row : change) { changeRowLength.push_back(std::sqrt(Dot(row, row))); }

    Dfbetas dfbetas;
    dfbetas.values = Matrix(numberOfObservations, std::vector<double>(numberOfParameters, 0.0));
    for (std::size_t i = 0; i < numberOfObservations; i++) {
        const double leverage = hat[i][i];
        const double residual = residuals[i];
        const double varianceWithout = (((n - p) * variance) - ((residual * residual) / (1.0 - leverage))) / (n - p - 1.0);

        for (std::size_t j = 0; j < numberOfParameters; j++) {
            dfbetas.values[i][j] = (change[j][i] / changeRowLength[j]) * (residual / (std::sqrt(varianceWithout) * (1.0 - leverage)));
        }
    }

    // Count the observations that are influential for at least one parameter
    dfbetas.threshold = 2.0 / std::sqrt(n);
    for (const std::vector<double>& row : dfbetas.values) {
        const bool influential = std::ranges::any_of(row, [&](double value) { return std::abs(value) > dfbetas.threshold; });
        if (influential) { dfbetas.numberInfluential++; }
    }
    return dfbetas;
}

/**************************************************************************************************************************************************************
NonlinearitySampleParameters()

Returns the 2p parameter sets used for the Beale and Linssen measures (Cooley and Naff, TWRI 3-B4, equation 5.6-14). For each parameter k, two sets are
placed either side of the estimates, minus then plus:

    b = estimates +/- sqrt(p F) x covariance[k] / sqrt(covariance[k][k])

where F is the F statistic for p and n - p degrees of freedom at the 95% level.
**************************************************************************************************************************************************************/
Matrix NonlinearitySampleParameters(const std::vector<double>& estimates, const Matrix& covariance, double fStatistic) {

    const std::size_t numberOfParameters = estimates.size();
    const double scale = std::sqrt(static_cast<double>(numberOfParameters) * fStatistic);

    Matrix samples;
    for (std::size_t k = 0; k < numberOfParameters; k++) {
        for (const double sign : { -1.0, +1.0 }) {
            std::vector<double> sample = estimates;
            for (std::size_t i = 0; i < numberOfParameters; i++) {
                sample[i] += sign * scale * covariance[k][i] / std::sqrt(covariance[k][k]);
            }
            samples.push_back(std::move(sample));
        }
    }
    return samples;
}

/**************************************************************************************************************************************************************
CalculateNonlinearityMeasures()

Returns Beale's and Linssen's measures of nonlinearity (Christensen and Cooley, equations 4 to 7). For each sample parameter set b:
- y(b)        is the simulated observations from the model (sampleSimulated)
- y_lin(b)    is the linearized approximation, y(estimates) + J (b - estimates)

    numerator = sum over samples of |y(b) - y_lin(b)|^2
    Beale     = p s^2 numerator / sum over samples of (|y(b) - y(estimates)|^2)^2
    Linssen   = p s^2 numerator / sum over samples of (|y_lin(b) - y(estimates)|^2)^2

The model is non-linear above 1 / F and effectively linear below 0.09 / F.
**************************************************************************************************************************************************************/
NonlinearityMeasures CalculateNonlinearityMeasures(const Matrix& jacobian, const std::vector<double>& estimates, const std::vector<double>& simulated,
                                                   const Matrix& sampleParameters, const Matrix& sampleSimulated, double variance, double fStatistic) {

    const double p = static_cast<double>(estimates.size());

    double numerator = 0.0;
    double denominatorBeale = 0.0;
    double denominatorLinssen = 0.0;
    for (std::size_t sample = 0; sample < sampleParameters.size(); sample++) {

        // Change in the parameters from the estimates
        std::vector<double> parameterChange;
        for (std::size_t i = 0; i < estimates.size(); i++) { parameterChange.push_back(sampleParameters[sample][i] - estimates[i]); }

        // Linearized approximation of the simulated observations
        std::vector<double> linearized = MultiplyMatrixVector(jacobian, parameterChange);
        for (std::size_t i = 0; i < linearized.size(); i++) { linearized[i] += simulated[i]; }

        // Differences used by the measures
        std::vector<double> modelMinusLinear;
        std::vector<double> modelMinusEstimate;
        std::vector<double> linearMinusEstimate;
        for (std::size_t i = 0; i < simulated.size(); i++) {
            modelMinusLinear.push_back(sampleSimulated[sample][i] - linearized[i]);
            modelMinusEstimate.push_back(sampleSimulated[sample][i] - simulated[i]);
            linearMinusEstimate.push_back(linearized[i] - simulated[i]);
        }

        // Accumulate the sums
        const double sumModelMinusEstimate = SumOfSquares(modelMinusEstimate);
        const double sumLinearMinusEstimate = SumOfSquares(linearMinusEstimate);
        numerator += SumOfSquares(modelMinusLinear);
        denominatorBeale += sumModelMinusEstimate * sumModelMinusEstimate;
        denominatorLinssen += sumLinearMinusEstimate * sumLinearMinusEstimate;
    }

    NonlinearityMeasures measures;
    measures.beale = (p * variance) * (numerator / denominatorBeale);
    measures.linssen = (p * variance) * (numerator / denominatorLinssen);
    measures.nonlinearThreshold = 1.0 / fStatistic;
    measures.linearThreshold = 0.09 / fStatistic;
    return measures;
}
