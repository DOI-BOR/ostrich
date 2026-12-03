#ifndef READ_UTILITY_H
#define READ_UTILITY_H


#include <charconv>
#include <cstddef>
#include <system_error>
#include <vector>
#include <string>
#include <string_view>
#include <span>
#include <optional>
#include <iostream>
#include <fstream>
#include <filesystem>



std::vector<std::vector<std::vector<double>>> ReadWorkerFiles(int numberOfWorkers, bool solveOnPrimary);
std::vector<std::vector<double>> ReadOutputFile();

// Splits a line into its whitespace separated tokens
std::vector<std::string> SplitTokens(std::string_view line);

// Parse a complete token as a number. Returns nothing if any part of the token is not part of the number.
std::optional<int> ParseInt(std::string_view token);
std::optional<double> ParseDouble(std::string_view token);                       // Accepts inf and nan, as written by std::format and printf
std::optional<std::vector<double>> ParseDoubles(std::span<const std::string> tokens); // Every token must be a number

// Checks if an iteration is already recorded in the results table of OstOutput0.txt
bool IsIterationRecorded(int iteration);


/**************************************************************************************************************************************************************
Reading the OSTRICH input file

ConfigFile holds the lines of the input file in memory and provides the token searches used by the algorithm constructors, together with small helpers for
splitting and converting the fields of a line. These replace the FILE* based FindToken(), CheckToken(), GetNxtDataLine() and sscanf() parsing.

The free functions are declared in the global namespace. A source file that defines its own functions with the same names (for example in an anonymous
namespace) should not include this header.
**************************************************************************************************************************************************************/

// Whitespace as understood by the legacy input parsers
inline constexpr std::string_view kWhitespace = " \t\r\n";

bool IsWhitespace(char c);                                                       // True for a space, tab, carriage return or line feed
std::string Trimmed(std::string_view text);                                      // Copy of the text without leading or trailing whitespace
std::string ToLower(std::string text);                                           // Lower case copy of the text, independent of the user's locale
bool Contains(std::string_view text, std::string_view part);                     // True if the text contains the part
std::string Field(const std::string& line, int index);                           // Whitespace separated field at the index (0 = first), or empty
bool IsYes(const std::string& line);                                             // True if the second field of the line starts with "yes" (any case)


/**************************************************************************************************************************************************************
ReadFieldValue()

Reads the number in the field at the given index (0 = first field) of a line into value. Like sscanf(), a leading number is accepted and the rest of the field
is ignored (so "20.5" reads as 20 into an int), and a leading '+' sign is allowed. Returns false and leaves value unchanged if the field is missing or does
not start with a number, so a setting keeps its default value.
**************************************************************************************************************************************************************/
template <typename T>
bool ReadFieldValue(const std::string& line, int index, T& value) {

	// Get the field, allowing for the '+' sign that std::from_chars does not accept
	const std::string field = Field(line, index);
	std::string_view text = field;
	if (text.starts_with('+')) {
		text.remove_prefix(1);
	}

	// Convert the leading number of the field
	T parsed{};
	const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), parsed);

	// Keep the current value if no number was found
	if (error != std::errc{} || end == text.data()) {
		return false;
	}

	// Store the number
	value = parsed;
	return true;
}


/**************************************************************************************************************************************************************
class ConfigFile

Holds the lines of the Ostrich input file in memory and provides the token searches used by the constructors. Each search follows the rules of the legacy
FindToken(), CheckToken() and GetNxtDataLine() routines: lines starting with '#' are comments, and a token matches any line that contains it.
**************************************************************************************************************************************************************/
class ConfigFile {
public:
	// Read all lines of the file. Exits the program if the file cannot be opened; caller names the calling function in the error message.
	ConfigFile(std::string fileName, std::string_view caller);

	// Move back to the start of the file
	void Rewind() { m_Next = 0; }

	// Find the next line containing the token. On success the position moves past that line, otherwise the file is rewound.
	std::optional<std::string> Check(std::string_view token);

	// Find the next line containing the token; exits the program if the token is missing
	std::string Find(std::string_view token);

	// Return the next trimmed line that is neither blank nor a comment; exits the program at the end of the file
	std::string Next();

private:
	std::string m_FileName;                                                      // Name of the file, used in error messages
	std::vector<std::string> m_Lines;                                            // Lines of the file
	std::size_t m_Next = 0;                                                      // Index of the next line to search
};

#endif 