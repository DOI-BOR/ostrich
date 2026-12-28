// MPI must be included first so the stub or real MPI headers set up their types
#include <mpi.h>

// Algorithms and containers: std::transform, std::reverse, std::array
#include <algorithm>
#include <array>

// Character, time and math support: std::tolower, std::chrono, std::pow
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>

// C library facilities still required by the public interface (FILE *, qsort, rand)
#include <cstdio>
#include <cstdlib>
#include <cstring>

// File handling: std::filesystem::remove, std::ifstream / std::ofstream
#include <filesystem>
#include <fstream>
#include <iostream>

// Ownership and string handling: std::unique_ptr, std::string, std::string_view
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>

// Error codes for non-throwing filesystem calls, and dynamic arrays
#include <system_error>
#include <vector>

// Ostrich headers for statistics, the public utility interface, and error handling
#include "StatUtility.h"
#include "Utility.h"
#include "Exception.h"

/******************************************************************************
File-private state and helpers.

Everything in this unnamed namespace is visible only inside Utility.cpp. The
public functions declared in Utility.h keep their original C-style signatures
because roughly seventy other source files call them that way.
******************************************************************************/
namespace {

/*
Global strings, these strings are set by command line arguments or by the
Ostrich configuration file. They remain fixed-size writable char arrays because
callers write into them directly (e.g. strcpy(GetOstFileName(), "OstIn.txt")).
*/
char gOstExePath[DEF_STR_SZ] = "";  // the path to Ostrich.exe
char gOstFileName[DEF_STR_SZ] = ""; // main input file name (usually OstIn.txt)
char gExeDirName[DEF_STR_SZ] = "";  // set by cfg file (or defaults to ".")
char gInFileName[DEF_STR_SZ] = "";  // set internally, main configuration file
char gSrgFileName[DEF_STR_SZ] = ""; // set internally, surrogate module configuration file
char gDynFileName[DEF_STR_SZ] = ""; // set internally, surrogate model configuration file
char gOstExeOut[DEF_STR_SZ] = "";   // file receiving model stdout and stderr
bool gOstExeOutInitialized = false; // true once gOstExeOut has been resolved

/* ----------------
Global random seed state.
------------------ */
bool gSeedInitialized = false;            // true once the seed has been read or set
unsigned int gRandomSeed = 258;           // default seed if none is configured
unsigned int gRandomIndex = 0;            // position in the pre-generated random list
std::vector<unsigned int> gRandomNumbers; // optional pre-generated random numbers
long long gRandomCount = 0;               // random numbers returned by MyRand()

/* -----------------
Whether or not a multi-objective algorithm has been selected.
-------------------- */
bool gAlgIsMO = false;

// The optimization or analysis program selected in the input file
ProgramType gProgChoice{};

/*
Global storage for the current line of input. The buffer is shared with the
token search routines (FindToken, CheckToken, GetNxtDataLine) and is returned
to callers by GetCurDataLine(), so it must stay a contiguous char buffer.
*/
std::vector<char> gLine;

/******************************************************************************
FileCloser / FilePtr

Lets std::unique_ptr own a C stdio FILE handle so it is closed automatically.
FILE handles are still needed where a handle is passed to the shared token
search routines, which take a FILE * as part of the public interface.
******************************************************************************/
struct FileCloser {
   // Close the file when the owning unique_ptr goes out of scope
   void operator()(FILE * pFile) const {
      if (pFile != nullptr) {
         std::fclose(pFile);
      }
   }
};
using FilePtr = std::unique_ptr<FILE, FileCloser>;

/******************************************************************************
OpenFile()

Open a C stdio file and wrap it so that it is closed automatically.
******************************************************************************/
FilePtr OpenFile(const char * pName, const char * pMode) {
   // A null result is returned as an empty FilePtr, which tests false
   return FilePtr(std::fopen(pName, pMode));
} /* end OpenFile() */

/******************************************************************************
LineBufferSize()

Size of the shared line buffer, in the int form expected by fgets().
******************************************************************************/
int LineBufferSize() {
   // fgets() takes an int count, so narrow the vector size explicitly
   return static_cast<int>(gLine.size());
} /* end LineBufferSize() */

/******************************************************************************
CopyToBuffer()

Copy text into one of the fixed-size global buffers, truncating if necessary
so the buffer can never overflow.
******************************************************************************/
template <std::size_t N>
void CopyToBuffer(char (&dest)[N], std::string_view src) {
   // Leave room for the terminating null character
   const std::size_t count = (std::min)(src.size(), N - 1);

   // Copy the characters and terminate the string
   std::copy_n(src.data(), count, dest);
   dest[count] = NULLSTR;
} /* end CopyToBuffer() */

/******************************************************************************
WriteToCallerBuffer()

Copy text into a buffer supplied by a caller of the public interface. As with
the original strcpy() based code, the caller is responsible for providing a
buffer large enough to hold the result.
******************************************************************************/
void WriteToCallerBuffer(char * pDest, std::string_view src) {
   // Copy the characters, then add the terminating null character
   std::copy_n(src.data(), src.size(), pDest);
   pDest[src.size()] = NULLSTR;
} /* end WriteToCallerBuffer() */

/******************************************************************************
IsWhitespace()

Returns true if char is whitespace, false otherwise.
******************************************************************************/
bool IsWhitespace(char c) {
   // Space, tab, newline and carriage return count as whitespace
   return (c == ' ') || (c == '\t') || (c == '\n') || (c == '\r');
} /* end IsWhitespace() */

// The whitespace characters removed by Trimmed() and MyTrim() (same set as IsWhitespace())
constexpr std::string_view kWhitespace = " \t\r\n";

/******************************************************************************
Trimmed()

Return a copy of the text with leading and trailing whitespace removed.
******************************************************************************/
std::string Trimmed(std::string_view text) {
   // Find the first non-whitespace character; none means the result is empty
   const std::size_t first = text.find_first_not_of(kWhitespace);
   if (first == std::string_view::npos) {
      return std::string();
   }

   // Find the last non-whitespace character and return everything in between
   const std::size_t last = text.find_last_not_of(kWhitespace);
   return std::string(text.substr(first, last - first + 1));
} /* end Trimmed() */

/******************************************************************************
ToLower()

Return a lower-case copy of the text.
******************************************************************************/
std::string ToLower(std::string text) {
   // Convert through unsigned char so non-ASCII bytes are handled safely
   std::transform(text.begin(), text.end(), text.begin(),
                  [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
   return text;
} /* end ToLower() */

/******************************************************************************
StartsWith() / Contains() / IsCommentLine() / StartsWithDigit()

Small predicates used when scanning input lines.
******************************************************************************/
bool StartsWith(std::string_view text, std::string_view prefix) {
   // Equivalent to strncmp(text, prefix, strlen(prefix)) == 0
   return text.substr(0, prefix.size()) == prefix;
} /* end StartsWith() */

bool Contains(std::string_view text, std::string_view token) {
   // Equivalent to strstr(text, token) != NULL
   return text.find(token) != std::string_view::npos;
} /* end Contains() */

bool IsCommentLine(std::string_view line) {
   // Ostrich comment lines begin with a '#' in the first column
   return (!line.empty()) && (line[0] == '#');
} /* end IsCommentLine() */

bool StartsWithDigit(std::string_view line) {
   // Data rows in OstModel*.txt files begin with a numeric run counter
   return (!line.empty()) && (line[0] >= '0') && (line[0] <= '9');
} /* end StartsWithDigit() */

/******************************************************************************
ExtractToken()

Shared implementation of ExtractString(). Reads the next whitespace-delimited
token starting at pLine into 'token'.

Returns the index just past the token, or -1 if the end of the line or string
was reached while reading the token (the token is still returned).
******************************************************************************/
int ExtractToken(const char * pLine, std::string & token) {
   token.clear();
   int i = 0;

   // Skip any leading spaces or tabs
   while ((pLine[i] == ' ') || (pLine[i] == '\t')) {
      i++;
   }

   // Read characters until more whitespace is found
   while ((pLine[i] != ' ') && (pLine[i] != '\t')) {
      // End of string or end of line: report it with -1
      if ((pLine[i] == NULLSTR) || (pLine[i] == '\n') || (pLine[i] == '\r')) {
         return -1;
      }

      // Append the character to the token and move on
      token.push_back(pLine[i]);
      i++;
   }

   return i;
} /* end ExtractToken() */

/******************************************************************************
AdvancePosition()

Move a parse position by the value returned from ExtractToken(). The original
code added the result directly to a char pointer, so a result of -1 stepped
back one character. That behaviour is kept, but the position is never allowed
to move before the start of the buffer (which was undefined behaviour).
******************************************************************************/
std::size_t AdvancePosition(std::size_t pos, int offset) {
   // Compute the new position using a signed type so a step back is possible
   const long long next = static_cast<long long>(pos) + offset;

   // Clamp at the start of the buffer
   return (next < 0) ? 0 : static_cast<std::size_t>(next);
} /* end AdvancePosition() */

/******************************************************************************
ParseLeadingInt()

Parse an integer from the start of the text, like sscanf(text, "%d", ...).
Returns true and sets 'value' on success; leaves 'value' unchanged otherwise.
******************************************************************************/
bool ParseLeadingInt(const std::string & text, int & value) {
   // Stream extraction skips leading whitespace and accepts a sign, like %d
   std::istringstream stream(text);
   int parsed = 0;

   // Only overwrite the caller's value if a number was actually read
   if (stream >> parsed) {
      value = parsed;
      return true;
   }

   return false;
} /* end ParseLeadingInt() */

/******************************************************************************
LongestLineInFile()

Return the length of the longest line in the file plus one (for the newline or
end-of-file marker), with a minimum of 1. This matches the character counting
the original fgetc() loops performed. Returns -1 if the file cannot be opened.
******************************************************************************/
int LongestLineInFile(const char * pName) {
   // Open in text mode so line endings are translated as fopen(..., "r") did
   std::ifstream inFile(pName);
   if (!inFile.is_open()) {
      return -1;
   }

   // An empty file still counts one character (the end-of-file marker)
   std::size_t longest = 1;
   std::string line;

   // Each line counts its characters plus its newline (or end-of-file marker)
   while (std::getline(inFile, line)) {
      longest = (std::max)(longest, line.size() + 1);
   }

   return static_cast<int>(longest);
} /* end LongestLineInFile() */

/******************************************************************************
ListOutputFiles()

Build the list of files matching [prefix]N[suffix] for N = 0, 1, 2, ... ,
stopping at the first number for which no file can be opened.
******************************************************************************/
std::vector<std::string> ListOutputFiles(std::string_view prefix, std::string_view suffix) {
   std::vector<std::string> names;

   // Keep counting up until a file in the sequence is missing
   for (int i = 0;; i++) {
      // Build the candidate file name, e.g. OstModel3.txt
      std::string name = std::string(prefix) + std::to_string(i) + std::string(suffix);

      // Stop at the first file that cannot be opened for reading
      if (!std::ifstream(name).is_open()) {
         break;
      }

      names.push_back(std::move(name));
   }

   return names;
} /* end ListOutputFiles() */

/******************************************************************************
WriteCopiedLine()

Write a line read with std::getline() to the output file, adding a newline
only if the source line had one. A line without a newline is the final line of
a file that does not end in a newline; std::getline() reports this through eof().
******************************************************************************/
void WriteCopiedLine(std::ofstream & outFile, const std::string & line, const std::ifstream & inFile) {
   // Write the text of the line itself
   outFile << line;

   // Restore the newline that std::getline() removed, if there was one
   if (!inFile.eof()) {
      outFile << '\n';
   }
} /* end WriteCopiedLine() */

/******************************************************************************
RemoveFileQuietly()

Delete a file if it exists, ignoring any error (like the C remove() call).
******************************************************************************/
void RemoveFileQuietly(const std::filesystem::path & name) {
   // The error_code overload never throws; failures are deliberately ignored
   std::error_code ignored;
   std::filesystem::remove(name, ignored);
} /* end RemoveFileQuietly() */

/******************************************************************************
OpenCommandPipe() / PipeCloser / PipePtr

Run a command with its standard output connected to a pipe that can be read
like a file. The C++ standard library has no equivalent, so the platform's own
call is used: _popen on Windows and POSIX popen elsewhere. Only the function
names differ; the behaviour is the same on every platform.
******************************************************************************/
struct PipeCloser {
   // Close the pipe (and wait for the command to finish) when no longer needed
   void operator()(FILE * pPipe) const {
#ifdef _WIN32
      _pclose(pPipe);
#else
      pclose(pPipe);
#endif
   }
};
using PipePtr = std::unique_ptr<FILE, PipeCloser>;

PipePtr OpenCommandPipe(const char * cmd) {
   // Windows needs "t" for text mode (\r\n becomes \n); POSIX pipes are already text
#ifdef _WIN32
   return PipePtr(_popen(cmd, "rt"));
#else
   return PipePtr(popen(cmd, "r"));
#endif
} /* end OpenCommandPipe() */

/******************************************************************************
CompDbl()

Compares 2 doubles, according to format specified by qsort()
******************************************************************************/
int CompDbl(UnchangeableVoidPtr arg1, UnchangeableVoidPtr arg2) {
   // Read the two values being compared
   const double v1 = *static_cast<const double *>(arg1);
   const double v2 = *static_cast<const double *>(arg2);

   // Negative, positive or zero, as qsort() expects
   if (v1 < v2) {
      return -1;
   }

   if (v1 > v2) {
      return 1;
   }

   return 0;
} /* end CompDbl() */

/******************************************************************************
MyTime()

Get the current time in seconds (since the epoch).
******************************************************************************/
unsigned int MyTime(void) {
   // Same value as time(NULL); used to seed the random number generator
   const auto now = std::chrono::system_clock::now();
   return static_cast<unsigned int>(std::chrono::system_clock::to_time_t(now));
} /* end MyTime() */

/******************************************************************************
MyTempName()

Generates a temporary file name
******************************************************************************/
char * MyTempName(UnmoveableString pStr) {
   // A counter keeps names unique within this process
   static int count = 0;

   // The processor id keeps names unique across processes
   int id = 0;
   MPI_Comm_rank(MPI_COMM_WORLD, &id);

   // Write a name such as OstTemp_00_01.txt into the caller's buffer
   std::snprintf(pStr, DEF_STR_SZ, "OstTemp_%02d_%02d.txt", id, count++);
   return pStr;
} /* end MyTempName() */

/******************************************************************************
ReadRandomSeed()

Reads the seed for the random number generator from the input file.
******************************************************************************/
unsigned int ReadRandomSeed(void) {
   // Find out which processor this is; each processor gets a different seed
   int id = 0;
   MPI_Comm_rank(MPI_COMM_WORLD, &id);

   // The shared token routines need a FILE handle, so open with stdio
   FilePtr pFile = OpenFile(GetInFileName(), "r");
   if (!pFile) {
      FileOpenFailure("ReadRandomSeed()", GetInFileName());
      return gRandomSeed;
   }

   // Look for a RandomSeed line in the input file
   if (CheckToken(pFile.get(), "RandomSeed", GetInFileName())) {
      // The line looks like "RandomSeed  <value>"; the label is discarded
      std::istringstream fields(GetCurDataLine());
      std::string label;
      int seed = 0;

      // If the value is missing the current seed is left unchanged
      if ((fields >> label) && (fields >> seed)) {
         gRandomSeed = static_cast<unsigned int>(seed);
      }
   } else {
      // No seed in the input file, so seed from the clock
      gRandomSeed = MyTime();
   }

   // Offset the seed by the processor id
   gRandomSeed += id;
   return gRandomSeed;
} /* end ReadRandomSeed() */

/******************************************************************************
SimpleWarmStart()

Find the best result in a list of OstModel*.txt files and store in "best"
vector. Returns the number of entries read from the nth file, where n is the
processor id.
******************************************************************************/
int SimpleWarmStart(int np, double * best) {
   // Find out which processor this is
   int pid = 0;
   MPI_Comm_rank(MPI_COMM_WORLD, &pid);

   // Gather the names of all OstModel*.txt files
   const std::vector<std::string> fileNames = ListOutputFiles("OstModel", ".txt");

   double bestVal = HUGE_VAL; // best objective function value seen so far
   std::string bestStr;       // parameter values that go with bestVal
   int count = 0;             // run counter from the most recent data line
   int retval = 0;            // run counter of the last line in this processor's file
   std::string token;

   for (std::size_t i = 0; i < fileNames.size(); i++) {
      // Stop at the first file that cannot be opened
      std::ifstream inFile(fileNames[i]);
      if (!inFile.is_open()) {
         break;
      }

      // Skip the header line
      std::string line;
      std::getline(inFile, line);

      // Each data line holds: run counter, objective value, parameter values
      while (std::getline(inFile, line)) {
         int j = ExtractToken(line.c_str(), token);

         // Don't process lines if the first entry is text
         if (StartsWithDigit(line)) {
            // Read the run counter
            count = std::atoi(token.c_str());

            // Read the objective function value
            const std::size_t pos = AdvancePosition(0, j);
            j = ExtractToken(line.c_str() + pos, token);
            const double tval = std::atof(token.c_str());

            // Keep the rest of the line (the parameter values) if this is the best so far
            if (tval < bestVal) {
               bestVal = tval;
               bestStr = line.c_str() + AdvancePosition(pos, j);
            }
         }
      }

      // Remember the last run counter found in this processor's own file
      if (static_cast<int>(i) == pid) {
         retval = count;
      }
   }

   if (!fileNames.empty()) {
      // Parse the parameter values of the best solution into the output array
      std::size_t pos = 0;
      for (int i = 0; i < np; i++) {
         const int j = ExtractToken(bestStr.c_str() + pos, token);
         best[i] = std::atof(token.c_str());
         pos = AdvancePosition(pos, j);
      }

      // Store the objective function value after the parameters
      best[np] = bestVal;
   }

   return retval;
} /* end SimpleWarmStart() */

} // namespace

/******************************************************************************
GetOstExeOut()

Retrieve the name of the output file where stdout and stderr of each model run
will be redirected.
******************************************************************************/
char * GetOstExeOut(void) {
   // Only read from the input file once
   if (gOstExeOutInitialized) {
      return gOstExeOut;
   }

   gOstExeOutInitialized = true;

   // Set the default file name
   CopyToBuffer(gOstExeOut, "OstExeOut.txt");

   // Search the input file for a user override of the default
   FilePtr pIn = OpenFile(GetOstFileName(), "r");
   if (!pIn) {
      return gOstExeOut;
   }

   if (CheckToken(pIn.get(), "ModelOutputRedirectionFile", GetOstFileName())) {
      // CheckToken() leaves the matching line in the shared line buffer
      char * line = GetCurDataLine();
      MyTrim(line);
      const std::string_view trimmedLine(line);

      // The token is 26 characters long, so a valid line needs at least 27
      if (trimmedLine.size() < 27) {
         LogError(ERR_IN_PARSE, "Bad ModelOutputRedirectionFile");
         ExitProgram(1);
         return gOstExeOut;
      }

      // Take everything after the token and strip surrounding whitespace
      std::string fileName = Trimmed(trimmedLine.substr(26));

      // Strip enclosing double quotes by turning them into spaces...
      if ((!fileName.empty()) && (fileName.front() == '"')) {
         fileName.front() = ' ';
      }
      if ((!fileName.empty()) && (fileName.back() == '"')) {
         fileName.back() = ' ';
      }

      // ...and then trimming those spaces away
      CopyToBuffer(gOstExeOut, Trimmed(fileName));
   }

   return gOstExeOut;
} /* end GetOstExeOut() */

/******************************************************************************
GetBestObjFunc()

Find the best result in a list of OstModel*.txt files.
******************************************************************************/
double GetBestObjFunc(int np) {
   // Space for np parameter values followed by the objective function value
   std::vector<double> best(static_cast<std::size_t>(np) + 1, 0.00);
   SimpleWarmStart(np, best.data());

   // The best objective function value is stored after the parameters
   return best[np];
} /* end GetBestObjFunc() */

/******************************************************************************
IsNonDominated()

Determine whether the given multi-objective solution is non-dominated
relative to the results stored in a list of OstModel*.txt files.
******************************************************************************/
bool IsNonDominated(double * pF, int nObj) {
   // Model output files live in the parent directory when running in a subdirectory
   const std::string_view curdir(GetExeDirName());
   std::string prefix = "OstModel";

   // Any directory other than the current one means "look one level up"
   if ((curdir != "") && (curdir != ".") && (curdir != "./") && (curdir != ".\\")) {
      // The / operator inserts the platform's separator ("..\OstModel" on Windows)
      prefix = (std::filesystem::path("..") / "OstModel").string();
   }

   // Gather the names of all OstModel*.txt files
   const std::vector<std::string> fileNames = ListOutputFiles(prefix, ".txt");

   bool bDominated = false;
   std::string token;
   for (const std::string & fileName : fileNames) {
      // Stop at the first file that cannot be opened
      std::ifstream inFile(fileName);
      if (!inFile.is_open()) {
         break;
      }

      // Skip the header line
      std::string line;
      std::getline(inFile, line);

      // Examine each data line in turn
      while (std::getline(inFile, line)) {
         std::size_t pos = 0;
         int j = ExtractToken(line.c_str(), token);
         int nDominated = 0;

         // Don't process lines if the first entry is text
         if (StartsWithDigit(line)) {
            for (int iObj = 0; iObj < nObj; iObj++) {
               // Move to and read the next objective value on the line
               pos = AdvancePosition(pos, j);
               j = ExtractToken(line.c_str() + pos, token);
               const double fval = std::atof(token.c_str());

               // Does the previous solution dominate on this objective?
               if (fval < pF[iObj]) {
                  nDominated++;
               }
            }
         }

         // Is the solution dominated across all objectives?
         if (nDominated == nObj) {
            bDominated = true;
            break;
         }
      }

      // No need to read further files once domination is found
      if (bDominated) {
         break;
      }
   }

   return !bDominated;
} /* end IsNonDominated() */

/******************************************************************************
AlgIsMultiObjective()
******************************************************************************/
bool AlgIsMultiObjective(void) {
   // Only work this out once; the program type does not change afterwards
   static bool checked = false;
   if (checked) {
      return gAlgIsMO;
   }

   checked = true;

   // SMOOTH, PADDS and ParaPADDS are the multi-objective algorithms
   gAlgIsMO = (gProgChoice == SMOOTH_PROGRAM) ||
              (gProgChoice == PADDS_PROGRAM) ||
              (gProgChoice == PARA_PADDS_PROGRAM);
   return gAlgIsMO;
} /* end AlgIsMultiObjective() */

/******************************************************************************
SetOstExePath()

Sets the path to the Ostrich executable.
******************************************************************************/
void SetOstExePath(IroncladString pPath) {
   // Copy the path into the fixed-size global buffer
   CopyToBuffer(gOstExePath, pPath);
} /* end SetOstExePath() */

/******************************************************************************
GetOstExePath()

Returns the path to the Ostrich executable.
******************************************************************************/
char * GetOstExePath(void) {
   return gOstExePath;
} /* end GetOstExePath() */

/******************************************************************************
SetProgramType()

Sets the type of the program.
******************************************************************************/
void SetProgramType(ProgramType progVal) {
   gProgChoice = progVal;
} /* end SetProgramType() */

/******************************************************************************
GetProgramType()

Returns the program type.
******************************************************************************/
ProgramType GetProgramType(void) {
   return gProgChoice;
} /* end GetProgramType() */

/******************************************************************************
GetRandomSeed()

Returns the seed for the random number generator.
******************************************************************************/
unsigned int GetRandomSeed(void) {
   // Read the seed from the input file the first time it is needed
   if (!gSeedInitialized) {
      gRandomSeed = ReadRandomSeed();
      gSeedInitialized = true;
   }

   return gRandomSeed;
} /* end GetRandomSeed() */

/******************************************************************************
RestoreRandomSeed()

Restores the seed for the random number generator by reading an existing
OstOutput0.txt file.
******************************************************************************/
void RestoreRandomSeed(void) {
   // Nothing to restore if there is no previous output file
   std::ifstream inFile("OstOutput0.txt");
   if (!inFile.is_open()) {
      return;
   }

   // The seed is written on a line beginning with this label
   const std::string_view label = "Seed for Random Nums.  :";
   std::string line;
   while (std::getline(inFile, line)) {
      if (StartsWith(line, label)) {
         // Convert the text after the label into the seed value
         gRandomSeed = std::atoi(Trimmed(std::string_view(line).substr(label.size())).c_str());
         gSeedInitialized = true;
         return;
      }
   }
} /* end RestoreRandomSeed() */

/******************************************************************************
ReadProgramType()

Reads the program type from the input file.
******************************************************************************/
ProgramType ReadProgramType(void) {
   /*
   Table of recognized program names, checked in order (the order matters,
   e.g. "ddsau" must be tested before "dds"). 'length' is the number of leading
   characters compared, exactly as in the original strncmp() calls. A length
   of 0 means the name may appear anywhere in the value (original strstr()).
   */
   struct ProgramName {
      std::string_view name; // lower-case program name from the input file
      std::size_t length;    // number of leading characters compared (0 = anywhere)
      ProgramType type;      // program selected when the name matches
   };
   static const ProgramName programNames[] = {
      // Evolutionary and sampling algorithms
      {"geneticalgorithm", 16, GA_PROGRAM},
      {"binarygeneticalgorithm", 22, BGA_PROGRAM},
      {"shuffledcomplexevolution", 24, SCEUA_PROGRAM},
      {"bisectionalgorithm", 18, BIS_PROGRAM},
      {"samplingalgorithm", 17, SMP_PROGRAM},

      // Particle swarm variants ("particleswarm" may appear anywhere in the value)
      {"particleswarm", 0, PSO_PROGRAM},
      {"appso", 5, APPSO_PROGRAM},
      {"pso-gml", 7, PSO_LEV_PROGRAM},

      // Simulated annealing variants
      {"simulatedannealing", 18, SA_PROGRAM},
      {"discretesimulatedannealing", 26, CSA_PROGRAM},
      {"vanderbiltsimulatedannealing", 28, VSA_PROGRAM},

      // Gradient-based and regression algorithms
      {"levenberg-marquardt", 19, LEV_PROGRAM},
      {"gml-ms", 6, GMLMS_PROGRAM},
      {"powell", 6, POWL_PROGRAM},
      {"steepest-descent", 16, STEEP_PROGRAM},
      {"fletcher-reeves", 15, FLRV_PROGRAM},

      // Model diagnostics and single evaluations
      {"regressionstatistics", 20, STATS_PROGRAM},
      {"jacobian", 8, JACOBIAN_PROGRAM},
      {"hessian", 7, HESSIAN_PROGRAM},
      {"gradient", 8, GRADIENT_PROGRAM},
      {"modelevaluation", 15, EVAL_PROGRAM},

      // Grid search and the DDS family ("ddsau" must come before "dds")
      {"gridalgorithm", 13, GRID_PROGRAM},
      {"ddsau", 5, DDSAU_PROGRAM},
      {"dds", 3, DDS_PROGRAM},
      {"paralleldds", 11, PDDS_PROGRAM},
      {"discretedds", 11, DDDS_PROGRAM},

      // Uncertainty analysis and samplers
      {"glue", 4, GLUE_PROGRAM},
      {"rejectionsampler", 16, RJSMP_PROGRAM},
      {"metropolissampler", 16, METRO_PROGRAM}, // original compared only 16 characters

      // Multi-objective algorithms and BEERS
      {"smooth", 6, SMOOTH_PROGRAM},
      {"padds", 5, PADDS_PROGRAM},
      {"parapadds", 9, PARA_PADDS_PROGRAM},
      {"beers", 5, BEERS_PROGRAM},
   };

   // The shared token routines need a FILE handle, so open with stdio
   FilePtr pFile = OpenFile(GetInFileName(), "r");
   if (!pFile) {
      FileOpenFailure("ReadProgramType()", GetInFileName());
      return gProgChoice;
   }

   if (CheckToken(pFile.get(), "ProgramType", GetInFileName())) {
      // The line looks like "ProgramType  <name>"; read the second field
      std::istringstream fields(GetCurDataLine());
      std::string label;
      std::string value;
      fields >> label >> value;

      // Names are matched case-insensitively
      value = Trimmed(ToLower(value));

      // Find the first table entry that matches the value
      bool found = false;
      for (const ProgramName & entry : programNames) {
         // Match anywhere (length 0) or on the leading 'length' characters
         const bool matches = (entry.length == 0)
                                 ? Contains(value, entry.name)
                                 : StartsWith(value, entry.name.substr(0, entry.length));

         // Use the first match and stop searching
         if (matches) {
            gProgChoice = entry.type;
            found = true;
            break;
         }
      }

      // Fall back to Levenberg-Marquardt for unrecognized names
      if (!found) {
         LogError(ERR_FILE_IO, "Unknown program type, defaulting to Levenberg-Marquardt");
         gProgChoice = LEV_PROGRAM;
      }
   } else {
      // No ProgramType line at all, so use the default
      LogError(ERR_FILE_IO, "No program type, defaulting to Levenberg-Marquardt");
      gProgChoice = LEV_PROGRAM;
   }

   return gProgChoice;
} /* end ReadProgramType() */

/******************************************************************************
GetOstFileName()

Retrieves a pointer to a global string that is the name of the Ostrich input
file (usually OstIn.txt).
******************************************************************************/
UnmoveableString GetOstFileName(void) {
   return gOstFileName;
} /* end GetOstFileName() */

/******************************************************************************
GetExeDirName()

Retrieves a pointer to a global string that is the name of the directory from
which the model is to be executed.
******************************************************************************/
UnmoveableString GetExeDirName(void) {
   return gExeDirName;
} /* end GetExeDirName() */

/******************************************************************************
MyStrLwr()

Converts a string to lower case
******************************************************************************/
void MyStrLwr(UnmoveableString pLine) {
   // Convert each character in place, going through unsigned char for safety
   const std::size_t length = std::strlen(pLine);
   std::transform(pLine, pLine + length, pLine,
                  [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
} /* end MyStrLwr() */

/******************************************************************************
MyStrRev()

Reverses a string.
******************************************************************************/
void MyStrRev(UnmoveableString pLine) {
   // Reverse the characters in place (the null terminator stays put)
   std::reverse(pLine, pLine + std::strlen(pLine));
} /* end MyStrRev() */

/******************************************************************************
MyTrim()

Removes leading and trailing whitespace from a string.
******************************************************************************/
void MyTrim(UnmoveableString pLine) {
   // Find the first non-whitespace character; none means the result is empty
   const std::string_view text(pLine);
   const std::size_t first = text.find_first_not_of(kWhitespace);
   if (first == std::string_view::npos) {
      pLine[0] = NULLSTR;
      return;
   }

   // Shift the text between the first and last non-whitespace characters to the
   // start of the buffer, then terminate it (memmove allows overlapping copies)
   const std::size_t length = text.find_last_not_of(kWhitespace) - first + 1;
   std::memmove(pLine, pLine + first, length);
   pLine[length] = NULLSTR;
} /* end MyTrim() */

/******************************************************************************
MyStrRep()

Replaces all occurences of find with replace in the provided string. If
replacement string is larger than the find string, it is up to the user to have
allocated enough space in pStr.

Returns the number of replacements made.
******************************************************************************/
int MyStrRep(UnmoveableString pStr, IroncladString pFind, IroncladString pRep) {
   const std::string_view find(pFind);
   const std::string_view rep(pRep);

   // An empty search string would never terminate, so there is nothing to do
   if (find.empty()) {
      return 0;
   }

   // Replacing text with itself changes nothing; just count the matches
   if (find == rep) {
      return MyStrOccur(pStr, pFind);
   }

   // Work on a std::string copy, then write the result back to the caller's buffer
   std::string text(pStr);
   int count = 0;
   if (find.size() >= rep.size()) {
      /*
      Replacement is not longer than the search text. As in the original
      implementation, each search restarts from the beginning of the string,
      so a match formed by an earlier replacement is also replaced.
      */
      std::size_t pos = text.find(find);
      while (pos != std::string::npos) {
         // Swap in the replacement and count it
         text.replace(pos, find.size(), rep);
         count++;

         // Search again from the start of the string
         pos = text.find(find);
      }
   } else {
      // Replacement is longer, so continue searching after each replacement
      std::size_t pos = text.find(find);
      while (pos != std::string::npos) {
         // Swap in the replacement and count it
         text.replace(pos, find.size(), rep);
         count++;

         // Resume the search just past the inserted text
         pos = text.find(find, pos + rep.size());
      }
   }

   // Copy the result back (the caller guarantees enough space)
   WriteToCallerBuffer(pStr, text);
   return count;
} /* end MyStrRep() */

/******************************************************************************
MyStrOccur()

Counts and returns the number of occurrences of pFind in the provided string
(pStr).
******************************************************************************/
int MyStrOccur(IroncladString pStr, IroncladString pFind) {
   const std::string_view text(pStr);
   const std::string_view find(pFind);

   // An empty search string would never terminate, so report no matches
   if (find.empty()) {
      return 0;
   }

   // Count non-overlapping matches, moving past each one found
   int count = 0;
   for (std::size_t pos = text.find(find); pos != std::string_view::npos;
        pos = text.find(find, pos + find.size())) {
      count++;
   }

   return count;
} /* end MyStrOccur() */

/******************************************************************************
MyStrDiff()

Reduce two strings into portions that are different.
******************************************************************************/
void MyStrDiff(UnmoveableString pStr1, UnmoveableString pStr2) {
   // Identical strings have no differing portion at all
   if (std::strcmp(pStr1, pStr2) == 0) {
      pStr1[0] = NULLSTR;
      pStr2[0] = NULLSTR;
      return;
   }

   // Lengths of both strings, and the length they have in common
   int r1 = static_cast<int>(std::strlen(pStr1));
   int r2 = static_cast<int>(std::strlen(pStr2));
   const int len = (std::min)(r1, r2);

   // Blank out the matching characters on the left-hand side
   int iLeft = 0;
   while ((iLeft < len) && (pStr1[iLeft] == pStr2[iLeft])) {
      pStr1[iLeft] = ' ';
      pStr2[iLeft] = ' ';
      iLeft++;
   }

   // Blank out the matching characters on the right-hand side
   r1 = r1 - 1;
   r2 = r2 - 1;

   // The index checks prevent reading before the start of either string
   while ((r1 >= 0) && (r2 >= 0) && (pStr1[r1] == pStr2[r2])) {
      pStr1[r1--] = ' ';
      pStr2[r2--] = ' ';

      // Stop once the right-hand scan reaches the left-hand boundary
      if ((r1 == iLeft) || (r2 == iLeft)) {
         break;
      }
   }

   // Remove the blanked-out characters
   MyTrim(pStr1);
   MyTrim(pStr2);
} /* end MyStrDiff() */

/******************************************************************************
MyStrProtect()

Adjust a string to protect the given parameter name. Surrounds all occurences
of name with '_' chars. For example, "par_x1" becomes "_par_x1_".
******************************************************************************/
void MyStrProtect(UnmoveableString pStr, IroncladString pName) {
   // Nothing to do if the name does not appear in the string
   if (!Contains(pStr, pName)) {
      return;
   }

   // Replace each occurrence of the name with _name_
   const std::string protectedName = "_" + std::string(pName) + "_";
   MyStrRep(pStr, pName, protectedName.c_str());
} /* end MyStrProtect() */

/******************************************************************************
MyStrUnProtect()

Adjust a string to unprotect the given parameter name. For example, if name is
"par_x1" then "_par_x1_" becomes "par_x1".
******************************************************************************/
void MyStrUnProtect(UnmoveableString pStr, IroncladString pName) {
   // Replace each occurrence of _name_ with the bare name
   const std::string protectedName = "_" + std::string(pName) + "_";
   MyStrRep(pStr, protectedName.c_str(), pName);
} /* end MyStrUnProtect() */

/******************************************************************************
GetInFileName()

Retrieves a pointer to a global string that is the name of the main
configuration file. This is a temporary file that does not include the
surrogate model sections.
******************************************************************************/
UnmoveableString GetInFileName(void) {
#ifdef ISOFIT_BUILD
   // IsoFit builds use the Ostrich input file directly
   CopyToBuffer(gInFileName, GetOstFileName());
   return gInFileName;
#else
   // The temporary file is only created on the first call
   static bool bFirstTime = true;
   if (!bFirstTime) {
      return gInFileName;
   }

   bFirstTime = false;

   // Open the Ostrich input file for reading
   std::ifstream oldFile(GetOstFileName());
   if (!oldFile.is_open()) {
      FileOpenFailure("GetInFileName()", GetOstFileName());
      return gInFileName;
   }

   // Look for a surrogate models section (ignoring comment lines)
   std::string line;
   bool hasSurrogates = false;
   while (std::getline(oldFile, line)) {
      // Stop at the first non-comment line holding the begin token
      if ((!IsCommentLine(line)) && Contains(line, "BeginSurrogateModels")) {
         hasSurrogates = true;
         break;
      }
   }

   // Don't create a temporary file if there is no surrogate model
   if (!hasSurrogates) {
      CopyToBuffer(gInFileName, GetOstFileName());
      return gInFileName;
   }

   // Create the temporary file that will hold the main configuration
   const char * pNewName = MyTempName(gInFileName);
   std::ofstream newFile(pNewName);
   if (!newFile.is_open()) {
      FileOpenFailure("GetInFileName()", pNewName);
      return gInFileName;
   }

   /*
   Go back to the start of the input file so the configuration that comes
   before the surrogate section is copied too. (The original C version never
   rewound the file here, so those lines were left out of the temporary file.)
   clear() resets the stream state before seekg() moves back to the beginning.
   */
   oldFile.clear();
   oldFile.seekg(0);

   // Copy non-comment lines up to the start of the surrogate section
   while (std::getline(oldFile, line)) {
      // Comment lines are never copied
      if (IsCommentLine(line)) {
         continue;
      }

      // Stop copying at the start of the surrogate section
      if (Contains(line, "BeginSurrogateModels")) {
         break;
      }

      // Any other line belongs to the main configuration
      WriteCopiedLine(newFile, line, oldFile);
   }

   // Skip lines up to and including the end of the surrogate section
   bool foundEnd = false;
   while (std::getline(oldFile, line)) {
      // The section ends at the first non-comment line holding the end token
      if ((!IsCommentLine(line)) && Contains(line, "EndSurrogateModels")) {
         foundEnd = true;
         break;
      }
   }

   // A section that is never closed is a fatal input error
   if (!foundEnd) {
      // Close the files first, since the failure handler ends the program
      newFile.close();
      oldFile.close();
      MissingTokenFailure("EndSurrogateModels", GetOstFileName());
      return nullptr;
   }

   // Copy the remaining non-comment lines
   while (std::getline(oldFile, line)) {
      if (!IsCommentLine(line)) {
         WriteCopiedLine(newFile, line, oldFile);
      }
   }

   return gInFileName;
#endif
} /* end GetInFileName() */

/******************************************************************************
GetSrgFileName()

Retrieves a pointer to a global string that is the name of the surrogate models
configuration file. This is a temporary file.
******************************************************************************/
UnmoveableString GetSrgFileName(void) {
   // The temporary file is only created on the first call
   static bool bFirstTime = true;
   if (!bFirstTime) {
      return gSrgFileName;
   }

   bFirstTime = false;

   // Open the Ostrich input file for reading
   std::ifstream oldFile(GetOstFileName());
   if (!oldFile.is_open()) {
      FileOpenFailure("GetSrgFileName()", GetOstFileName());
      return gSrgFileName;
   }

   // Create the temporary file that will hold the surrogate section
   const char * pNewName = MyTempName(gSrgFileName);
   std::ofstream newFile(pNewName);
   if (!newFile.is_open()) {
      FileOpenFailure("GetSrgFileName()", pNewName);
      return gSrgFileName;
   }

   // Search for the beginning of the surrogates section and copy that line
   std::string line;
   bool foundBegin = false;
   while (std::getline(oldFile, line)) {
      // The begin line itself is the first line of the new file
      if ((!IsCommentLine(line)) && Contains(line, "BeginSurrogateModels")) {
         WriteCopiedLine(newFile, line, oldFile);
         foundBegin = true;
         break;
      }
   }

   // A missing surrogate section is a fatal input error
   if (!foundBegin) {
      // Close the files first, since the failure handler ends the program
      newFile.close();
      oldFile.close();
      MissingTokenFailure("BeginSurrogateModels", GetOstFileName());
      return nullptr;
   }

   // Copy non-comment lines up to and including the end of the section
   bool foundEnd = false;
   while (std::getline(oldFile, line)) {
      // Comment lines are never copied
      if (IsCommentLine(line)) {
         continue;
      }

      // Copy the line, then stop if it closes the section
      WriteCopiedLine(newFile, line, oldFile);
      if (Contains(line, "EndSurrogateModels")) {
         foundEnd = true;
         break;
      }
   }

   // A section that is never closed is a fatal input error
   if (!foundEnd) {
      // Close the files first, since the failure handler ends the program
      newFile.close();
      oldFile.close();
      MissingTokenFailure("EndSurrogateModels", GetInFileName());
      return nullptr;
   }

   return gSrgFileName;
} /* end GetSrgFileName() */

/******************************************************************************
GetDynFileName()

Retrieves a pointer to a global string that is the name of one of the
surrogate models configuration file. This is a temporary file.
******************************************************************************/
UnmoveableString GetDynFileName(IroncladString pTok) {
   // Each call replaces the previous temporary file, so delete the old one
   static bool firstTime = true;
   if (!firstTime) {
      RemoveFileQuietly(gDynFileName);
   }

   firstTime = false;

   // A null token just cleans up the last temporary file
   if (pTok == nullptr) {
      return nullptr;
   }

   // Generate the section tokens for this surrogate model
   const std::string begTok = "Begin_" + std::string(pTok) + "_Model";
   const std::string endTok = "End_" + std::string(pTok) + "_Model";

   // Read from the surrogate module configuration file
   std::ifstream oldFile(GetSrgFileName());
   if (!oldFile.is_open()) {
      FileOpenFailure("GetDynFileName()", GetSrgFileName());
      return gDynFileName;
   }

   // Create the temporary file that will hold this model's section
   const char * pNewName = MyTempName(gDynFileName);
   std::ofstream newFile(pNewName);
   if (!newFile.is_open()) {
      FileOpenFailure("GetDynFileName()", pNewName);
      return gDynFileName;
   }

   // Search for the beginning of the model's section and copy that line
   std::string line;
   bool foundBegin = false;
   while (std::getline(oldFile, line)) {
      // The begin line itself is the first line of the new file
      if ((!IsCommentLine(line)) && Contains(line, begTok)) {
         WriteCopiedLine(newFile, line, oldFile);
         foundBegin = true;
         break;
      }
   }

   // A missing model section is a fatal input error
   if (!foundBegin) {
      // Close the files first, since the failure handler ends the program
      newFile.close();
      oldFile.close();
      MissingTokenFailure(begTok.c_str(), GetSrgFileName());
      return nullptr;
   }

   // Copy non-comment lines up to and including the end of the section
   bool foundEnd = false;
   while (std::getline(oldFile, line)) {
      // Comment lines are never copied
      if (IsCommentLine(line)) {
         continue;
      }

      // Copy the line, then stop if it closes the section
      WriteCopiedLine(newFile, line, oldFile);
      if (Contains(line, endTok)) {
         foundEnd = true;
         break;
      }
   }

   // A section that is never closed is a fatal input error
   if (!foundEnd) {
      // Close the files first, since the failure handler ends the program
      newFile.close();
      oldFile.close();
      MissingTokenFailure(endTok.c_str(), GetSrgFileName());
      return nullptr;
   }

   return gDynFileName;
} /* end GetDynFileName() */

/******************************************************************************
FindToken()

Locates the token in the file, file pointer will be positioned at the
following line.
******************************************************************************/
void FindToken(FILE * pFile, IroncladString token, IroncladString pName) {
   // Clear the shared line buffer before searching
   gLine[0] = NULLSTR;

   // Read lines until a non-comment line containing the token is found
   do {
      // Running out of file means the required token is missing
      if (std::feof(pFile) != 0) {
         std::fclose(pFile);
         MissingTokenFailure(token, pName);
      }

      // Read the next line into the shared buffer
      std::fgets(gLine.data(), LineBufferSize(), pFile);
   } while ((gLine[0] == '#') || (std::strstr(gLine.data(), token) == nullptr));
} /* end FindToken() */

/******************************************************************************
CheckToken()

Checks to see if the token exists in the file, file pointer will be
positioned at the following line if token is found, else file will
be rewound.
******************************************************************************/
bool CheckToken(FILE * pFile, IroncladString token, IroncladString pName) {
   // Clear the shared line buffer before searching
   gLine[0] = NULLSTR;

   // Read lines until a non-comment line containing the token is found
   do {
      // Running out of file means the token is absent; rewind for the caller
      if (std::feof(pFile) != 0) {
         std::rewind(pFile);
         return false;
      }

      // Read the next line into the shared buffer
      std::fgets(gLine.data(), LineBufferSize(), pFile);
   } while ((gLine[0] == '#') || (std::strstr(gLine.data(), token) == nullptr));
   return true;
} /* end CheckToken() */

/******************************************************************************
InitDataLine()

Initialize the data line. Passing a NULL argument will free up the memory.
******************************************************************************/
void InitDataLine(IroncladString pName) {
   // A null file name releases the line buffer
   if (pName == nullptr) {
      std::vector<char>().swap(gLine);
      return;
   }

   // Find the longest line in the file
   const int longest = LongestLineInFile(pName);
   if (longest < 0) {
      std::cout << "InitDataLine() : Couldn't open file |" << pName << "|\n";
      return;
   }

   // Allow twice the longest line, and only ever grow the buffer
   const std::size_t required = 2 * static_cast<std::size_t>(longest);
   if (required > gLine.size()) {
      gLine.assign(required, NULLSTR);
   }
} /* end InitDataLine() */

/******************************************************************************
GetCurDataLine()

Retrieve current line of input (whatever is stored in gLine).
******************************************************************************/
char * GetCurDataLine(void) {
   return gLine.data();
} /* end GetCurDataLine() */

/******************************************************************************
GetNxtDataLine()

Retrieve next line of input, skipping over comments and blank lines.
******************************************************************************/
char * GetNxtDataLine(FILE * pFile, IroncladString pName) {
   // Clear the shared line buffer before reading
   gLine[0] = NULLSTR;

   // Skip over comments (lines whose first char is '#') and blank lines
   do {
      // Running out of file here is an error
      if (std::feof(pFile) != 0) {
         std::fclose(pFile);
         EndOfFileFailure("GetNxtDataLine", pName);
      }

      // Read the next line and strip surrounding whitespace
      std::fgets(gLine.data(), LineBufferSize(), pFile);
      MyTrim(gLine.data());
   } while ((gLine[0] == '#') || (gLine[0] == NULLSTR));
   return gLine.data();
} /* end GetNxtDataLine() */

/******************************************************************************
IsNumeric()

Returns true if char is consistent with a numerical value, false otherwise.
******************************************************************************/
bool IsNumeric(char c) {
   // Digits are numeric
   if ((c >= '0') && (c <= '9')) {
      return true;
   }

   // Exponent markers, decimal point and signs can appear in numbers too
   return (c == 'E') || (c == 'e') || (c == '.') || (c == '+') || (c == '-');
} /* end IsNumeric() */

/******************************************************************************
ExtractFileName()

Parse a filename from pLine. Filenames can contain spaces in the middle and
so are terminated by TAB or ';' characters.

Returns the index of the beginning of the next string in pLine.
******************************************************************************/
int ExtractFileName(IroncladString pLine, UnmoveableString pOut) {
   int i = 0;

   // Skip leading whitespace and separators
   while (IsWhitespace(pLine[i]) || (pLine[i] == ';')) {
      i++;
   }

   // Copy characters up to a tab, newline, carriage return, ';' or end of string
   std::string name;
   while ((!IsWhitespace(pLine[i]) || (pLine[i] == ' ')) && (pLine[i] != ';') &&
          (pLine[i] != NULLSTR)) {
      name.push_back(pLine[i]);
      i++;
   }

   // For Linux compatibility, trim off any trailing spaces
   while ((!name.empty()) && (name.back() == ' ')) {
      name.pop_back();
   }

   WriteToCallerBuffer(pOut, name);

   // Skip past a semi-colon to prevent future parse errors
   if (pLine[i] == ';') {
      i++;
   }

   return i;
} /* end ExtractFileName() */

/******************************************************************************
ExtractString()

Parse a string from pLine. Strings are separated/terminated by whitespace
characters.

Returns the index of the beginning of the next string in pLine.

Returns -1 if no whitespace tokens could be find.
******************************************************************************/
int ExtractString(IroncladString pLine, UnmoveableString pOut) {
   // Read the token, then copy it into the caller's buffer
   std::string token;
   const int next = ExtractToken(pLine, token);
   WriteToCallerBuffer(pOut, token);
   return next;
} /* end ExtractString() */

/******************************************************************************
ExtractColString()

Parse a column string from pLine. Column strings are separated/terminated by
the 'tok' character.

Returns the index of the beginning of the next string in pLine.

Returns -1 if the specified token could not be found.
******************************************************************************/
int ExtractColString(IroncladString pLine, UnmoveableString pOut, char tok) {
   std::string column;
   int i = 0;

   // Read until the separator character is found
   while (pLine[i] != tok) {
      // End of string or end of line before the separator: report -1
      if ((pLine[i] == NULLSTR) || (pLine[i] == '\n') || (pLine[i] == '\r')) {
         WriteToCallerBuffer(pOut, column);
         return -1;
      }

      // Append the character to the column text
      column.push_back(pLine[i]);
      i++;
   }

   // Return the column text in the caller's buffer
   WriteToCallerBuffer(pOut, column);

   // Increment by 1 to skip over the separator
   return i + 1;
} /* end ExtractColString() */

/******************************************************************************
GetMaxLineSizeInString()

Returns maximum size of a line in the string.
******************************************************************************/
int GetMaxLineSizeInString(IroncladString pStr) {
   const std::string_view text(pStr);
   std::size_t maxLength = 0;
   std::size_t start = 0;

   // Walk through the string one line at a time
   while (start < text.size()) {
      const std::size_t newline = text.find('\n', start);
      std::size_t length = 0;
      if (newline == std::string_view::npos) {
         // The final unterminated line also counts its end-of-string marker
         length = text.size() - start + 1;
         start = text.size();
      } else {
         // A newline-terminated line counts only its visible characters
         length = newline - start;
         start = newline + 1;
      }

      maxLength = (std::max)(maxLength, length);
   }

   // Include space for carriage return
   return static_cast<int>(maxLength) + 1;
} /* end GetMaxLineSizeInString() */

/******************************************************************************
GetMaxLineSizeInFile()

Returns maximum size of a line in the file.
******************************************************************************/
int GetMaxLineSizeInFile(IroncladString fname) {
   // Unreadable files report a size of zero
   const int longest = LongestLineInFile(fname);
   if (longest < 0) {
      return 0;
   }

   // Add one for the string terminator
   return longest + 1;
} /* end GetMaxLineSizeInFile() */

/******************************************************************************
ValidateExtraction()

Tests the results of an ExtractColString() or ExtractString() call. Arguments
are as follows:

j    - result of previous call to ExtractColString() or ExtractString()
cur  - the column entry that was expected to be extracted
last - the last possible column entry (the loop termination index)
pF   - the name of the calling routine (for inclusing in an error message)

Returns j or 0 if extraction is ok. Exits program gracefully otherwise.
******************************************************************************/
int ValidateExtraction(int j, int cur, int last, const char * pF) {
   // A successful extraction is passed straight through
   if (j != -1) {
      return j;
   }

   // Reaching the end of the line on the last item in sequence is ok
   if (cur == (last - 1)) {
      return 0;
   }

   // Otherwise the input ended too early, which is fatal
   const std::string msg = std::string(pF) + " : Unexpected end of input";
   LogError(ERR_FILE_IO, msg.c_str());
   ExitProgram(1);
   return 0;
} /* end ValidateExtraction() */

/******************************************************************************
CheckExtraction()

Tests the results of an ExtractColString() or ExtractString() call. Arguments
are as follows:

j    - result of previous call to ExtractColString() or ExtractString()
cur  - the column entry that was expected to be extracted
last - the last possible column entry (the loop termination index)
pF   - the name of the calling routine (for inclusing in an error message)

Returns j or 0 if extraction is ok. Logs and error and returns -1 otherwise.
******************************************************************************/
int CheckExtraction(int j, int cur, int last, const char * pF) {
   // A successful extraction is passed straight through
   if (j != -1) {
      return j;
   }

   // Reaching the end of the line on the last item in sequence is ok
   if (cur == (last - 1)) {
      return 0;
   }

   // Otherwise log the problem and let the caller decide what to do
   const std::string msg = std::string(pF) + " : Unexpected end of input";
   LogError(ERR_FILE_IO, msg.c_str());
   return -1;
} /* end CheckExtraction() */

/******************************************************************************
SortInc()

Sorts a list of numbers in increasing order.
******************************************************************************/
void SortInc(Unmoveable1DArray v, int size) {
   // Nothing to sort for empty (or invalid) sizes
   if (size <= 0) {
      return;
   }

   /*
   std::qsort is kept (rather than std::sort) because it places equal values
   such as 0.0 and -0.0 in exactly the same order as before, so any values
   written out after sorting are unchanged.
   */
   std::qsort(v, static_cast<std::size_t>(size), sizeof(double), CompDbl);
} /* end SortInc() */

/******************************************************************************
MatMult()

Multiplies two matrices and stores result in mOut.
******************************************************************************/
void MatMult(Ironclad2DArray m1, Ironclad2DArray m2, Unmoveable2DArray mOut,
             int row1, int row2, int col2) {
   // Each output entry is the dot product of a row of m1 and a column of m2
   for (int i = 0; i < row1; i++) {
      for (int j = 0; j < col2; j++) {
         double sum = 0.00;

         // Accumulate in the same order as before so results are unchanged
         for (int k = 0; k < row2; k++) {
            sum += (m1[i][k] * m2[k][j]);
         }

         mOut[i][j] = sum;
      }
   }
} /* end MatMult() */

/******************************************************************************
VectMult()

Multiples a vector and a matrix and stores resulting vector in vOut.
******************************************************************************/
void VectMult(Ironclad2DArray m, Ironclad1DArray v, Unmoveable1DArray vOut,
              int rows, int cols) {
   // Each output entry is the dot product of a matrix row with the vector
   for (int i = 0; i < rows; i++) {
      double sum = 0.00;
      for (int j = 0; j < cols; j++) {
         sum += (m[i][j] * v[j]);
      }

      vOut[i] = sum;
   }
} /* end VectMult() */

/******************************************************************************
MatInv()

Inverts a matrix and stores result in inv without altering m.

Returns true if successful, false otehrwise.
******************************************************************************/
bool MatInv(Ironclad2DArray m, Unmoveable2DArray inv, int size) {
   // Working copy kept between calls to avoid repeated allocation
   static std::vector<std::vector<double>> copy;

   // Empty input arguments signify deletion of the copy matrix
   if ((m == nullptr) && (inv == nullptr) && (size == 0)) {
      std::vector<std::vector<double>>().swap(copy);
      return true;
   }

   /*-------------------------------------------------
   Copy input matrix and work off of the copy, because
   the inversion algorithm will destroy the input matrix.
   ---------------------------------------------------*/
   // Grow the copy if this matrix is larger than any seen before
   if (size > static_cast<int>(copy.size())) {
      copy.assign(size, std::vector<double>(size, 0.00));
   }

   // A size-only call signifies creation of the copy matrix only
   if ((m == nullptr) && (inv == nullptr)) {
      return true;
   }

   // Copy the input matrix
   for (int row = 0; row < size; row++) {
      for (int col = 0; col < size; col++) {
         copy[row][col] = m[row][col];
      }
   }

   // Initialize the inverse to the identity matrix
   for (int row = 0; row < size; row++) {
      for (int col = 0; col < size; col++) {
         inv[row][col] = 0.00;
      }

      inv[row][row] = 1.00;
   }

   // Use Gauss-Jordan elimination with partial pivoting
   for (int i = 0; i < size; i++) {
      // Determine the pivot row (largest magnitude in this column)
      double maxVal = std::fabs(copy[i][i]);
      int pivRow = i;
      for (int row = i; row < size; row++) {
         // Keep track of the largest magnitude seen so far
         const double val = std::fabs(copy[row][i]);
         if (val > maxVal) {
            maxVal = val;
            pivRow = row;
         }
      }

      // Check for a singular matrix
      if (maxVal <= NEARLY_ZERO) {
         LogError(ERR_SING_MAT, "MatInv(): pivot too small");
         return false;
      }

      // Perform the pivot by swapping rows of both matrices
      if (pivRow != i) {
         // Columns left of i are already zero in the working copy
         for (int pivCol = i; pivCol < size; pivCol++) {
            std::swap(copy[i][pivCol], copy[pivRow][pivCol]);
         }

         // The whole row is swapped in the inverse
         for (int pivCol = 0; pivCol < size; pivCol++) {
            std::swap(inv[i][pivCol], inv[pivRow][pivCol]);
         }
      }

      // Eliminate this column from every other row
      for (int row = 0; row < size; row++) {
         if (row != i) {
            // Scale factor that zeroes this row's entry in column i
            const double sf = (copy[row][i] / copy[i][i]);
            for (int col = i; col < size; col++) {
               copy[row][col] -= (sf * copy[i][col]);
            }

            // Apply the same row operation to the inverse
            for (int col = 0; col < size; col++) {
               inv[row][col] -= (sf * inv[i][col]);
            }
         }
      }
   }

   // Divide each row through by its diagonal entry
   for (int row = 0; row < size; row++) {
      const double sf = copy[row][row];

      // Scaling both matrices leaves the identity in the working copy
      for (int col = 0; col < size; col++) {
         copy[row][col] /= sf;
         inv[row][col] /= sf;
      }
   }

   // The inverse is now complete
   return true;
} /* end MatInv() */

/******************************************************************************
CholeskyDecomp()

Decomposes matrix (A) into the product of a matrix (L) and it's transpose (LT),
using Cholesky decomposition method. If matrix A is not symmetric, the
decomposition proceeds, but symmetry is faked by using the average of Aij and Aji
in place of non-symmetrical values. This allows the routine to be used in
situations where only approximate symmetry is required. Likewise, if matrix A is
not positive definite, this too will be faked by using absolute values.

Returns
    0  if A is symmetric and positive definite
    1  if A is positive definite, but non-symmetric
    2  if A is not positive definite, but is symmetric
    3  if A is not positive definite and non-symmetric
******************************************************************************/
int CholeskyDecomp(Ironclad2DArray A, Unmoveable2DArray L, Unmoveable2DArray LT, int size) {
   // Check symmetry
   bool isSym = true;
   for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
         if (std::fabs(A[i][j] - A[j][i]) > NEARLY_ZERO) {
            isSym = false;
         }
      }
   }

   // Set up the initial L matrix as the symmetric average of A
   for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
         L[i][j] = 0.5 * (A[i][j] + A[j][i]);
      }
   }

   // Perform the decomposition
   bool isPos = true;
   for (int i = 0; i < size; i++) {
      for (int j = i; j < size; j++) {
         // Subtract the contributions of the previous columns
         double sum = L[i][j];
         for (int k = i - 1; k >= 0; k--) {
            sum -= L[i][k] * L[j][k];
         }

         if (i == j) {
            // A non-positive diagonal means A is not positive definite; fake it
            if (sum <= 0.00) {
               isPos = false;
               sum = std::fabs(sum) + NEARLY_ZERO;
            }

            LT[j][i] = std::sqrt(sum);
         } else {
            // Off-diagonal entries are scaled by the diagonal
            L[j][i] = sum / LT[i][i];
         }
      }
   }

   // Copy the diagonal from LT to L
   for (int i = 0; i < size; i++) {
      L[i][i] = LT[i][i];
   }

   // Zero the upper triangle
   for (int i = 0; i < size; i++) {
      for (int j = i + 1; j < size; j++) {
         L[i][j] = 0.00;
      }
   }

   // Fill the transpose
   for (int i = 0; i < size; i++) {
      for (int j = 0; j < size; j++) {
         LT[i][j] = L[j][i];
      }
   }

   // Set the error code and return
   int errCode = 0;

   // Bit 1: the matrix was not symmetric
   if (!isSym) {
      errCode += 1;
   }

   // Bit 2: the matrix was not positive definite
   if (!isPos) {
      errCode += 2;
   }

   return errCode;
} /* end CholeskyDecomp() */

/******************************************************************************
DotProduct()

Compute the dot product of two vectors.
******************************************************************************/
double DotProduct(Ironclad1DArray v1, Ironclad1DArray v2, int size) {
   // Accumulate the element-wise products in order
   double sum = 0.00;
   for (int i = 0; i < size; i++) {
      sum += v1[i] * v2[i];
   }

   return sum;
} /* end DotProduct() */

/******************************************************************************
CheckOverflow()

Checks to see if a number is too big. If overflow occurs, returns true.
******************************************************************************/
bool CheckOverflow(double num) {
   /*
   NaN and positive infinity indicate overflow. Negative infinity does not:
   the original test was (num * num == num), which is false for -infinity.
   */
   return std::isnan(num) || (num == HUGE_VAL);
} /* end CheckOverflow() */

/******************************************************************************
GetElapsedTics()

Get a high-resolution time stamp in seconds. Only differences between two
calls are meaningful.
******************************************************************************/
double GetElapsedTics(void) {
   // steady_clock is monotonic, so differences are never negative
   const auto sinceEpoch = std::chrono::steady_clock::now().time_since_epoch();

   // Convert to a floating point number of seconds
   return std::chrono::duration<double>(sinceEpoch).count();
} /* end GetElapsedTics() */

/******************************************************************************
GetElapsedTime()

Get the time elapsed (in seconds) from the start of the program.
******************************************************************************/
unsigned int GetElapsedTime(void) {
   // The start time is recorded on the first call
   static const unsigned int start = MyTime();
   return (MyTime() - start);
} /* end GetElapsedTime() */

/******************************************************************************
MyRand()

Generates a 32-bit random number by successive calls to rand(), which may be
limited to a maximum value less than 2^32-1
******************************************************************************/
unsigned int MyRand(void) {
   static bool seedSet = false;     // has the seed been applied yet?
   static bool fileChecked = false; // has OstRandomNumbers.txt been looked for?
   static bool useFile = false;     // are pre-generated numbers being used?

   // Count the numbers, so that the sequence can be continued by a warm start
   gRandomCount++;

   // On the first call, set the random seed
   if (!seedSet) {
      seedSet = true;
      std::srand(GetRandomSeed());
      gRandomIndex = GetRandomSeed();
   }

   // On the first call, check for a file of pre-generated random numbers
   if (!fileChecked) {
      fileChecked = true;
      std::ifstream inFile("OstRandomNumbers.txt");
      if (inFile.is_open()) {
         useFile = true;

         // The first line holds the number of values in the file
         std::string line;
         std::getline(inFile, line);
         int numRandoms = 0;
         ParseLeadingInt(line, numRandoms);
         gRandomNumbers.assign(static_cast<std::size_t>((std::max)(numRandoms, 0)), 0U);

         // Read one value per line
         for (unsigned int & value : gRandomNumbers) {
            std::getline(inFile, line);

            // As before, a final line without a newline is not used
            if (inFile.eof()) {
               break;
            }

            // Store the value; an unreadable line leaves it as zero
            int parsed = 0;
            if (ParseLeadingInt(line, parsed)) {
               value = static_cast<unsigned int>(parsed);
            }
         }
      }
   }

   // Special operation (e.g. testing mode): use the pre-generated values
   if (useFile && (!gRandomNumbers.empty())) {
      const std::size_t count = gRandomNumbers.size();

      // The index is kept in range, even when it starts at the seed value
      const unsigned int r = gRandomNumbers[gRandomIndex % count];
      gRandomIndex = static_cast<unsigned int>((gRandomIndex + 1) % count);
      return r;
   }

   // Normal operation: rand() may already cover the full 31-bit range
   if (RAND_MAX >= MY_RAND_MAX) {
      return static_cast<unsigned int>(std::rand());
   }

   // Otherwise build a 31-bit value from four rand() calls (kept in this order)
   const unsigned int t1 = (static_cast<unsigned int>(std::rand()) & 0x0000007F) << 24;
   const unsigned int t2 = (static_cast<unsigned int>(std::rand()) & 0x000000FF) << 16;
   const unsigned int t3 = (static_cast<unsigned int>(std::rand()) & 0x000000FF) << 8;
   const unsigned int t4 = (static_cast<unsigned int>(std::rand()) & 0x000000FF);
   return (t1 | t2 | t3 | t4);
} /* end MyRand() */

/******************************************************************************
GetRandomNumberCount()

Returns the number of random numbers returned by MyRand() so far. With the seed,
this gives the position in the random number sequence.
******************************************************************************/
long long GetRandomNumberCount(void) {
   return gRandomCount;
} /* end GetRandomNumberCount() */

/******************************************************************************
RestoreRandomNumbers()

Starts the random number sequence from a seed and skips the numbers that were
already used, so that a warm start continues the sequence of a previous run.
******************************************************************************/
void RestoreRandomNumbers(unsigned int seed, long long count) {
   // The first call to MyRand() applies the default seed, so make it before the seed is replaced
   MyRand();

   // Start the sequence again from the requested seed, which is now the seed in use
   gRandomSeed = seed;
   gSeedInitialized = true;
   std::srand(seed);
   gRandomIndex = seed;
   gRandomCount = 0;

   // Skip the numbers that were already used
   while (gRandomCount < count) {
      MyRand();
   }
} /* end RestoreRandomNumbers() */

/******************************************************************************
MyRandCleanup()

Free up the list of pre-generated random numbers.
******************************************************************************/
void MyRandCleanup(void) {
   // Release the list and reset the read position
   if (!gRandomNumbers.empty()) {
      std::vector<unsigned int>().swap(gRandomNumbers);
      gRandomIndex = 0;
   }
} /* end MyRandCleanup() */

/**********************************************************************
MyGaussRand()

Returns a random number sampled from a normal distribution with
mean of m and a standard deviation of s.
**********************************************************************/
double MyGaussRand(double m, double s) {
   // Draw a probability, then convert it to a number of standard deviations
   const double p = UniformRandom();
   const double r = StdNormInvCDF(p);

   // Scale and shift to the requested distribution
   return (m + r * s);
} /* end MyGaussRand() */

/**********************************************************************
		UniformRandom
-----------------------------------------------------------------------
	return uniformly distributed random number between 0 and 1
	coded by James Craig
**********************************************************************/
double UniformRandom(void) {
   // Scale the 31-bit random integer into the range [0, 1]
   return static_cast<double>(MyRand()) / static_cast<double>(MY_RAND_MAX);
} /* end UniformRandom() */

/**********************************************************************
		GaussRandom
-----------------------------------------------------------------------
	returns a standard Gaussian random number
	based upon the well-known Marsagalia-Bray Algorithm
	coded by James Craig
**********************************************************************/
double GaussRandom(void) {
   double work1 = 0.0;
   double work2 = 0.0;
   double work3 = 2.0;

   // Pick random points in the unit square until one falls inside the unit circle
   while ((work3 >= 1.0) || (work3 == 0.0)) {
      work1 = 2.0 * UniformRandom() - 1.0;
      work2 = 2.0 * UniformRandom() - 1.0;
      work3 = work1 * work1 + work2 * work2;
   }

   // Polar transform (std::pow is kept rather than sqrt so results are unchanged)
   work3 = std::pow((-2.0 * std::log(work3)) / work3, 0.5);

   // Pick one of the two deviates at random (don't worry about using both)
   if (UniformRandom() < 0.5) {
      return work1 * work3;
   }

   return work2 * work3;
} /* end GaussRandom() */

/******************************************************************************
MyMin() / MyMax() / iMax()

Minimum and maximum helpers. These keep their own comparisons (rather than
std::min / std::max) because the argument returned when a value is NaN differs.
******************************************************************************/
double MyMin(double a, double b) {
   return (a < b ? a : b);
} /* end MyMin() */

double MyMax(double a, double b) {
   return (a > b ? a : b);
} /* end MyMax() */

int iMax(const int a, const int b) {
   return (a > b ? a : b);
} /* end iMax() */

/******************************************************************************
GetPreciseValAsStr()

Write a number (x) to the specified string (valStr) using the requested number
of digits of precision.
******************************************************************************/
void GetPreciseValAsStr(UnmoveableString pOut, double x) {
   // Precision outside the supported range of 1 to 32 digits falls back to 6
   int precision = GetNumDigitsOfPrecision();
   if ((precision < 1) || (precision > 32)) {
      precision = 6;
   }

   // printf-style formatting is used so the text is identical to before
   std::array<char, 64> buffer{};
   std::snprintf(buffer.data(), buffer.size(), "%.*E", precision, x);

   // Copy the formatted number into the caller's buffer
   WriteToCallerBuffer(pOut, buffer.data());
} /* end GetPreciseValAsStr() */

/******************************************************************************
ExecuteCommandLine()

Execute the the given command line.
******************************************************************************/
void ExecuteCommandLine(IroncladString cmd, bool isRead, IroncladString fileName, IroncladString paramName) {
   // Run the command with its standard output connected to a pipe
   PipePtr pPipe = OpenCommandPipe(cmd);
   if (!pPipe) {
      return;
   }

   /*
   Always read all of the output, so the command can never stall on a full
   pipe. When isRead is true the output is saved; otherwise it is discarded.
   */
   std::array<char, DEF_STR_SZ> buffer{};
   std::ofstream outFile;
   // Read the output in chunks of up to DEF_STR_SZ - 1 characters, as before
   while (std::fgets(buffer.data(), DEF_STR_SZ, pPipe.get()) != nullptr) {
      if (!isRead) {
         continue;
      }

      // Open the output file for appending on the first chunk only
      if (!outFile.is_open()) {
         outFile.open(fileName, std::ios::app);
      }

      // Write "paramName <output>" to the file
      outFile << paramName << ' ' << buffer.data();
   }
} /* end ExecuteCommandLine() */


/******************************************************************************
NumberedFilePath()

Return the path of the numbered file [stem][number][extension] in the working
directory, e.g. NumberedFilePath("OstPsoGeneration_", 3, ".txt") gives
<working directory>/OstPsoGeneration_3.txt.
******************************************************************************/
std::filesystem::path NumberedFilePath(std::string_view stem, int number, std::string_view extension) {
   // Join the parts of the name and place it in the working directory
   return std::filesystem::current_path() / (std::string(stem) + std::to_string(number) + std::string(extension));
} /* end NumberedFilePath() */

/******************************************************************************
ListNumberedFiles()

Return every file in the working directory named [stem][number][extension],
paired with its number. Unlike ListOutputFiles(), numbers do not need to be
consecutive. The files are returned in no particular order.
******************************************************************************/
std::vector<std::pair<int, std::filesystem::path>> ListNumberedFiles(std::string_view stem, std::string_view extension) {
   std::vector<std::pair<int, std::filesystem::path>> files;

   // Scan the working directory; the error_code overload never throws, so an unreadable directory gives an empty list
   std::error_code error;
   for (const auto & entry : std::filesystem::directory_iterator(std::filesystem::current_path(), error)) {
      // Only regular files can be numbered files
      if (!entry.is_regular_file()) {
         continue;
      }

      // The name must start with the stem and end with the extension, with room for a number in between
      const std::string name = entry.path().filename().string();
      if (!name.starts_with(stem) || !name.ends_with(extension) || name.size() <= stem.size() + extension.size()) {
         continue;
      }

      // The characters between the stem and the extension must form a non-negative integer
      const std::string_view digits = std::string_view(name).substr(stem.size(), name.size() - stem.size() - extension.size());
      int number = 0;
      const auto [end, parseError] = std::from_chars(digits.data(), digits.data() + digits.size(), number);
      if (parseError != std::errc{} || end != digits.data() + digits.size() || number < 0) {
         continue;
      }

      // Keep the file with its number
      files.emplace_back(number, entry.path());
   }

   return files;
} /* end ListNumberedFiles() */

/******************************************************************************
PopInitTypeName()

Return the input file name of a population initialization method. Unknown
values are reported as "random", the default method.
******************************************************************************/
std::string_view PopInitTypeName(int initType) {
   // Names match the values accepted for InitPopulationMethod
   switch (initType) {
      case QUAD_TREE_INIT: return "quadtree";
      case LHS_INIT: return "lhs";
      default: return "random";
   }
} /* end PopInitTypeName() */

/******************************************************************************
PopInitTypeFromName()

Return the population initialization method for an input file name, or
nothing if the name is not a method. Names are compared as given, so callers
reading user input should convert it to lower case first.
******************************************************************************/
std::optional<int> PopInitTypeFromName(std::string_view name) {
   // Compare against each of the supported method names
   if (name == "random") { return RANDOM_INIT; }
   if (name == "quadtree") { return QUAD_TREE_INIT; }
   if (name == "lhs") { return LHS_INIT; }

   // The name is not a supported method
   return std::nullopt;
} /* end PopInitTypeFromName() */
