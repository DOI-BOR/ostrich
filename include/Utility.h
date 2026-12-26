#ifndef UTILITY_H
#define UTILITY_H

// Shared Ostrich types (FILE, ProgramType, the String/Array typedefs, DEF_STR_SZ)
#include "MyHeaderInc.h"

// C++ library types used by the numbered file and population initialization functions
#include <filesystem>
#include <optional>
#include <string_view>
#include <utility>
#include <vector>


/******************************************************************************
MPI message tags used when exchanging work between processors.
******************************************************************************/
inline constexpr int MPI_RESULTS_TAG = 1; // message contains results
inline constexpr int MPI_DATA_TAG    = 2; // message contains input/parameter data
inline constexpr int MPI_REQUEST_TAG = 3; // message is a request for work
inline constexpr int MPI_INDEX_TAG   = 4; // message is an index
inline constexpr int MPI_QUIT_TAG    = 5; // quit message

/******************************************************************************
Random numbers, seeds and timing
******************************************************************************/
// Largest value returned by MyRand() (2^31 - 1)
inline constexpr int MY_RAND_MAX = 0x7FFFFFFF;

unsigned int MyRand(void);                  // Return a random integer in the range [0, MY_RAND_MAX]
long long GetRandomNumberCount(void);       // Number of random numbers returned by MyRand() so far
void RestoreRandomNumbers(unsigned int seed, long long count); // Continue a random number sequence after 'count' numbers
void MyRandCleanup(void);                   // Release any pre-generated random numbers read from OstRandomNumbers.txt
double MyGaussRand(double m, double s);     // Return a normally distributed random number with mean m and standard deviation s
double UniformRandom(void);                 // Return a uniformly distributed random number in [0, 1]
double GaussRandom(void);                   // Return a standard normal random number (Marsaglia-Bray polar method)

unsigned int GetElapsedTime(void);          // Seconds elapsed since the first call to this function
double GetElapsedTics(void);                // High-resolution time stamp in seconds; only differences are meaningful

// Seed handling: read once from the input file, or restored from OstOutput0.txt
unsigned int GetRandomSeed(void);
void RestoreRandomSeed(void);

/******************************************************************************
Program configuration
******************************************************************************/
bool AlgIsMultiObjective(void);             // True if the selected program is a multi-objective algorithm
char * GetOstExeOut(void);                  // Name of the file that receives stdout and stderr from model runs

// Program type selected in the input file
ProgramType GetProgramType(void);
void SetProgramType(ProgramType progVal);
ProgramType ReadProgramType(void);

// Path to the Ostrich executable
void SetOstExePath(IroncladString pPath);
char * GetOstExePath(void);

// Run a command; when isRead is true its output is appended to fileName
void ExecuteCommandLine(IroncladString cmd, bool isRead, IroncladString fileName, IroncladString paramName);

/******************************************************************************
Input and temporary file names. The returned buffers are DEF_STR_SZ bytes long
and may be written to by the caller.
******************************************************************************/
UnmoveableString GetOstFileName(void);             // main input file (usually OstIn.txt)
UnmoveableString GetExeDirName(void);              // model execution directory
UnmoveableString GetInFileName(void);              // input file without surrogate sections
UnmoveableString GetSrgFileName(void);             // surrogate section of the input file
UnmoveableString GetDynFileName(IroncladString pTok); // one surrogate model's section

/******************************************************************************
Reading the input file. These share a single line buffer, which is sized by
InitDataLine() and returned by GetCurDataLine().
******************************************************************************/
void InitDataLine(IroncladString pName);                                    // Size the shared line buffer for the named file (nullptr frees the buffer)
void FindToken(FILE * pFile, IroncladString token, IroncladString pName);   // Position the file after the next line containing token; exits if missing
bool CheckToken(FILE * pFile, IroncladString token, IroncladString pName);  // As FindToken(), but returns false (and rewinds) if the token is missing
char * GetNxtDataLine(FILE * pFile, IroncladString pName);                  // Read the next non-blank, non-comment line (trimmed)
char * GetCurDataLine(void);                                                // The line most recently read into the shared buffer

// Size of the longest line (plus terminator) in a string or a file
int GetMaxLineSizeInString(IroncladString pStr);
int GetMaxLineSizeInFile(IroncladString fname);

/******************************************************************************
Parsing fields out of a line. Each Extract function returns the index of the
next field, or -1 if the end of the line was reached.
******************************************************************************/
bool IsNumeric(char c);                                                         // True if c can appear in a number (digits, sign, '.', 'e', 'E')

int ExtractFileName(IroncladString pLine, UnmoveableString pOut);               // File name terminated by a tab or ';' (may contain spaces)
int ExtractString(IroncladString pLine, UnmoveableString pOut);                 // Field separated by spaces or tabs
int ExtractColString(IroncladString pLine, UnmoveableString pOut, char tok);    // Field terminated by the tok character
int ValidateExtraction(int j, int cur, int last, const char * pF);              // Check an Extract result; ValidateExtraction() exits on error, CheckExtraction() returns -1
int CheckExtraction(int j, int cur, int last, const char * pF);

/******************************************************************************
String manipulation (in place)
******************************************************************************/
void MyTrim(UnmoveableString pLine);                                            // remove leading and trailing whitespace
void MyStrLwr(UnmoveableString pLine);                                          // convert to lower case
void MyStrRev(UnmoveableString pLine);                                          // reverse the characters
int MyStrRep(UnmoveableString pStr, IroncladString pFind, IroncladString pRep); // Replace every pFind with pRep; the caller must allow room for growth
int MyStrOccur(IroncladString pStr, IroncladString pFind);                      // Count non-overlapping occurrences of pFind
void MyStrDiff(UnmoveableString pStr1, UnmoveableString pStr2);                 // Reduce two strings to the portions where they differ
void MyStrProtect(UnmoveableString pStr, IroncladString pName);                 // Wrap every occurrence of pName in underscores, or remove that wrapping
void MyStrUnProtect(UnmoveableString pStr, IroncladString pName);

// Write x in scientific notation using the configured number of digits of precision
void GetPreciseValAsStr(UnmoveableString pOut, double x);

/******************************************************************************
Numbers, vectors and matrices
******************************************************************************/
// True if num is NaN or positive infinity
bool CheckOverflow(double num);

// Minimum and maximum (NaN handling differs from std::min / std::max)
double MyMin(double a, double b);
double MyMax(double a, double b);
int iMax(const int a, const int b);

// Sort doubles in increasing order
void SortInc(Unmoveable1DArray v, int size);

// mOut = m1 * m2, where m1 is row1 x row2 and m2 is row2 x col2
void MatMult(Ironclad2DArray m1, Ironclad2DArray m2, Unmoveable2DArray mOut, int row1, int row2, int col2);

// vOut = m * v, where m is rows x cols
void VectMult(Ironclad2DArray m, Ironclad1DArray v, Unmoveable1DArray vOut, int rows, int cols);
double DotProduct(Ironclad1DArray v1, Ironclad1DArray v2, int size);

// Invert m into inv; MatInv(nullptr, nullptr, 0) frees the internal work space
bool MatInv(Ironclad2DArray m, Unmoveable2DArray inv, int size);

// A = L * LT; returns 0, or adds 1 if A is not symmetric and 2 if not positive definite
int CholeskyDecomp(Ironclad2DArray A, Unmoveable2DArray L, Unmoveable2DArray LT, int size);

/******************************************************************************
Warm start support (reading previous OstModel*.txt results)
******************************************************************************/
// Best objective function value found so far
double GetBestObjFunc(int np);

// True if no saved solution dominates pF across all nObj objectives
bool IsNonDominated(double * pF, int nObj);

/******************************************************************************
Numbered files, named [stem][number][extension] in the working directory, such
as the per-generation checkpoints OstPsoGeneration_3.txt
******************************************************************************/
// Path of the numbered file for a number, in the working directory
std::filesystem::path NumberedFilePath(std::string_view stem, int number, std::string_view extension);

// Numbered files in the working directory with their numbers, in no particular order
std::vector<std::pair<int, std::filesystem::path>> ListNumberedFiles(std::string_view stem, std::string_view extension);

/******************************************************************************
Population initialization methods (InitPopulationMethod in the input file)
******************************************************************************/
// Input file name of a method: "random", "quadtree" or "lhs"
std::string_view PopInitTypeName(int initType);

// Method for an input file name (case-sensitive, lower case); nothing if the name is not a method
std::optional<int> PopInitTypeFromName(std::string_view name);

#endif /* UTILITY_H */
