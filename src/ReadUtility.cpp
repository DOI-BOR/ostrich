#include "ReadUtility.h"

#include <algorithm>
#include <charconv>
#include <locale>
#include <ranges>
#include <sstream>
#include <system_error>

#include "Exception.h"

std::vector<double> ParseLineToDoubles(std::string line) {

	// Create a vector to hold the converted values
	std::vector<double> parsedValues;

	// Create the offset value for the line
	std::string::size_type offset_line = 0;

	// Remove trailling whitespaces
	while (line.back() == ' ') {
		line.pop_back();
	}

	// Parse the values from the line
	while (offset_line < line.length()) {

		// Create the offset value for the substring
		std::string::size_type offset_substring = 0;

		// Read a line from the file
		double value = std::stod(line.substr(offset_line), &offset_substring);

		// Append the line into the holder
		parsedValues.push_back(value);

		// Add the subtring offset to the line offset to shift the line
		offset_line += offset_substring;

	}

	// Return to the calling function
	return parsedValues;

}


std::vector<std::vector<std::vector<double>>> ReadWorkerFiles(int numberOfWorkers, bool solveOnPrimary) {

	// Set the starting worker number
	int startingWorker = 0;

	// Define the vector to hold the data
	std::vector<std::vector<std::vector<double>>> previousSolves;

	if (!solveOnPrimary) {
		// Increment the starting counter
		startingWorker = 1;

		// Push back an empty value
		std::vector<std::vector<double>> temp;
		previousSolves.push_back(temp);
	}

	// Iterate on the worker files
	for (int entryWorker = startingWorker; entryWorker < numberOfWorkers; entryWorker++) {
		// Create the name of the file
		// TODO: This should be combined into a function from ModelWorker::Write if it works
		std::filesystem::path filePath = std::filesystem::current_path();
		filePath /= "OstModel" + std::to_string(entryWorker) + ".txt";
		filePath = filePath.lexically_normal();

		// Create the vector to hold the data
		std::vector<std::vector<double>> workerSolves;

		// Open the file
		std::fstream workerFile;
		workerFile.open(filePath, std::ios::in);
		
		// Read each line and extract information
		std::string line;
		while (std::getline(workerFile, line)) {
			// Every solve starts with its number, which separates it from a header line
			const std::vector<std::string> tokens = SplitTokens(line);
			if (tokens.empty()) {
				continue;
			}

			if (ParseInt(tokens[0])) {
				// Append the line into the vector for the file
				workerSolves.push_back(ParseLineToDoubles(line));
			} else {
				// A header starts a new run. If an earlier run used the same folder, its solves come first and are not part of this analysis.
				workerSolves.clear();
			}
		}

		// Close the worker file
		workerFile.close();

		// Append the worker information into the final data vector
		previousSolves.push_back(workerSolves);

	}

	// Return the worker solves to the calling function
	return previousSolves;

}


std::vector<std::vector<double>> ReadOutputFile() {

	// Create the name of the file
	// TODO: This should be combined into a function from ModelWorker::Write if it works
	std::filesystem::path filePath = std::filesystem::current_path();
	filePath /= "OstOutput0.txt";
	filePath = filePath.lexically_normal();

	// Create the holder for the iteration information
	std::vector<std::vector<double>> iterationValues;

	// Open the file
	std::fstream workerFile;
	workerFile.open(filePath, std::ios::in);

	// Read each line and extract the iteration information
	int lineCounter = 0;
	std::string line;

	bool parseLine = false;
	while (std::getline(workerFile, line)) {
		// Check for when the iteration block begins
		if (line.substr(0, 3) == "Run") {
			parseLine = true;
			continue;
		}

		if (parseLine && line.length() > 2) {
			// Parse the values from the line
			iterationValues.push_back(ParseLineToDoubles(line));

		} else if (parseLine) {
			// Disable the parse and continue to the next steps
			parseLine = false;
			break;

		}

		// Increment the line counter 
		lineCounter++;
	}

	// Return the iteration values to the calling function
	return iterationValues;

		

}


/******************************************************************************
SplitTokens()

Splits a line into its whitespace separated tokens. Blank lines give an empty
vector.
******************************************************************************/
std::vector<std::string> SplitTokens(std::string_view line) {

	// Holder for the tokens of the line
	std::vector<std::string> tokens;

	// Stream extraction skips any amount of whitespace between tokens
	std::istringstream stream{ std::string(line) };
	for (std::string token; stream >> token;) {
		tokens.push_back(std::move(token));
	}

	// Return the tokens to the calling function
	return tokens;
}


/******************************************************************************
ParseInt()

Parses a complete token as an integer. Returns nothing if the token is empty,
out of range, or contains anything other than the number.
******************************************************************************/
std::optional<int> ParseInt(std::string_view token) {

	// Convert the token without the locale and allocation overhead of streams
	int value = 0;
	const auto [end, error] = std::from_chars(token.data(), token.data() + token.size(), value);

	// The conversion must succeed and use every character of the token
	if (error != std::errc{} || end != token.data() + token.size()) {
		return std::nullopt;
	}

	// Return the value to the calling function
	return value;
}


/******************************************************************************
ParseDouble()

Parses a complete token as a double. Accepts fixed and scientific notation,
and the inf and nan forms written by std::format and printf. Returns nothing
if the token contains anything other than the number.
******************************************************************************/
std::optional<double> ParseDouble(std::string_view token) {

	// std::from_chars does not accept a leading '+' sign, so remove one if present
	if (token.starts_with('+')) {
		token.remove_prefix(1);
	}

	// Convert the token. from_chars reads the shortest round-trip form written by std::format exactly.
	double value = 0.0;
	const auto [end, error] = std::from_chars(token.data(), token.data() + token.size(), value);

	// The conversion must succeed and use every character of the token
	if (error != std::errc{} || end != token.data() + token.size()) {
		return std::nullopt;
	}

	// Return the value to the calling function
	return value;
}


/******************************************************************************
ParseDoubles()

Parses every token as a double. Returns nothing if any token is not a number.
******************************************************************************/
std::optional<std::vector<double>> ParseDoubles(std::span<const std::string> tokens) {

	// Holder for the values, sized for every token
	std::vector<double> values;
	values.reserve(tokens.size());

	// Convert each token, stopping at the first one that is not a number
	for (const std::string& token : tokens) {
		const std::optional<double> value = ParseDouble(token);
		if (!value) {
			return std::nullopt;
		}
		values.push_back(*value);
	}

	// Return the values to the calling function
	return values;
}


/******************************************************************************
IsIterationRecorded()

Checks if an iteration is already recorded in OstOutput0.txt. Records are
written by WriteRecord2() as the iteration number followed by numbers only,
which separates them from the setup and metrics text in the file. Every line
of the file is checked, so records written after a previous warm start are
also found.

Used when warm starting, to avoid recording an iteration twice if the analysis
was interrupted after the iteration was recorded.
******************************************************************************/
bool IsIterationRecorded(int iteration) {

	// Open the output file. A missing file means nothing has been recorded.
	std::ifstream file("OstOutput0.txt");

	// Check each line of the file
	for (std::string line; std::getline(file, line);) {
		const std::vector<std::string> tokens = SplitTokens(line);

		// A record has the iteration number, the objective, and at least one more value
		if (tokens.size() < 3 || ParseInt(tokens[0]) != iteration) {
			continue;
		}

		// The rest of the record must be numbers, which excludes text lines that happen to start with the same number
		const auto isNumber = [](const std::string& token) { return ParseDouble(token).has_value(); };
		if (std::ranges::all_of(tokens | std::views::drop(1), isNumber)) {
			return true;
		}
	}

	// No record of the iteration was found
	return false;
}


/**************************************************************************************************************************************************************
IsWhitespace()

Returns true if the character is a space, tab, carriage return or line feed.
**************************************************************************************************************************************************************/
bool IsWhitespace(char c) {
	return kWhitespace.find(c) != std::string_view::npos;
}

/**************************************************************************************************************************************************************
Trimmed()

Returns a copy of the text without leading or trailing whitespace.
**************************************************************************************************************************************************************/
std::string Trimmed(std::string_view text) {
	// Locate the first and last non-whitespace characters
	const std::size_t first = text.find_first_not_of(kWhitespace);
	if (first == std::string_view::npos) {
		return {};
	}
	const std::size_t last = text.find_last_not_of(kWhitespace);

	// Copy the characters between them
	return std::string(text.substr(first, last - first + 1));
}

/**************************************************************************************************************************************************************
ToLower()

Returns a lower case copy of the text.
**************************************************************************************************************************************************************/
std::string ToLower(std::string text) {
	// Use the classic "C" locale so results do not depend on the user's locale settings
	const std::locale& classic = std::locale::classic();
	std::ranges::transform(text, text.begin(), [&classic](char c) { return std::tolower(c, classic); });
	return text;
}

/**************************************************************************************************************************************************************
Contains()

Returns true if the text contains the given part.
**************************************************************************************************************************************************************/
bool Contains(std::string_view text, std::string_view part) {
	return text.find(part) != std::string_view::npos;
}

/**************************************************************************************************************************************************************
Field()

Returns the whitespace-separated field at the given index (0 = first field), or an empty string if the line has fewer fields.
**************************************************************************************************************************************************************/
std::string Field(const std::string& line, int index) {
	// Stream the line one field at a time
	std::istringstream stream(line);
	std::string field;

	// Skip ahead to the requested field
	for (int entry = 0; entry <= index; entry++) {
		if (!(stream >> field)) {
			return {};
		}
	}
	return field;
}

/**************************************************************************************************************************************************************
IsYes()

Returns true if the second field of the line starts with "yes" (any case).
**************************************************************************************************************************************************************/
bool IsYes(const std::string& line) {
	return ToLower(Field(line, 1)).starts_with("yes");
}


/**************************************************************************************************************************************************************
ConfigFile::ConfigFile()

Reads all lines of the file into memory. Exits the program if the file cannot be opened, naming the calling function in the error message.
**************************************************************************************************************************************************************/
ConfigFile::ConfigFile(std::string fileName, std::string_view caller) : m_FileName(std::move(fileName)) {

	// Open the file, stopping the program if it cannot be read
	std::ifstream file(m_FileName);
	if (!file) {
		FileOpenFailure(std::string(caller).c_str(), m_FileName.c_str());
	}

	// Store each line, without its line ending
	for (std::string line; std::getline(file, line);) {
		m_Lines.push_back(std::move(line));
	}
}

/**************************************************************************************************************************************************************
ConfigFile::Check()

Finds the next line containing the token. On success the position moves past that line; otherwise the file is rewound and nothing is returned.
**************************************************************************************************************************************************************/
std::optional<std::string> ConfigFile::Check(std::string_view token) {

	// Search forward from the current position
	for (std::size_t entry = m_Next; entry < m_Lines.size(); entry++) {
		const std::string& line = m_Lines[entry];

		// Skip comments and lines without the token
		if (!line.starts_with('#') && Contains(line, token)) {
			m_Next = entry + 1;
			return line;
		}
	}

	// Token not found
	m_Next = 0;
	return std::nullopt;
}

/**************************************************************************************************************************************************************
ConfigFile::Find()

Finds the next line containing the token. Exits the program if the token is missing.
**************************************************************************************************************************************************************/
std::string ConfigFile::Find(std::string_view token) {

	// Search for the token, stopping the program if it is missing
	std::optional<std::string> line = Check(token);
	if (!line) {
		MissingTokenFailure(std::string(token).c_str(), m_FileName.c_str());
	}
	return line.value_or(std::string());
}

/**************************************************************************************************************************************************************
ConfigFile::Next()

Returns the next trimmed line that is neither blank nor a comment. Exits the program at the end of the file.
**************************************************************************************************************************************************************/
std::string ConfigFile::Next() {

	// Skip blank lines and comments
	while (m_Next < m_Lines.size()) {
		std::string line = Trimmed(m_Lines[m_Next++]);
		if (!line.empty() && !line.starts_with('#')) {
			return line;
		}
	}

	// Ran out of lines
	EndOfFileFailure("GetNxtDataLine", m_FileName.c_str());
	return {};
}
