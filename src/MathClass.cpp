#include "MathClass.h"

// Shared token and number parsing (SplitTokens, ParseDouble), used to read Jacobian records
#include "ReadUtility.h"

#include <algorithm>
#include <format>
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
