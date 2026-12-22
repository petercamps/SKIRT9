/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef TEXTINFILE_HPP
#define TEXTINFILE_HPP

#include "Array.hpp"
#include "CompileTimeUtils.hpp"
#include "InputColumns.hpp"
#include <fstream>
class Log;
class SimulationItem;

////////////////////////////////////////////////////////////////////

/** This class allows reading a table of floating point values from a column text file with support
    for unit conversions. The filename is specified in the constructor, and information about the
    columns expected in the file is specified by calling the addColumn() function for each column.

    This class reads resource files and regular column text files. A user input file can also be
    provided as a bundle in an HDF5 file, and must therefore be read through the ColumnInFile
    class, which offers the same functions as this class and which uses this class to read a
    regular file.

    When reading a column text file, empty lines and lines starting with # are ignored, except for
    the unit specification header lines described below. Other lines must contain a predefined
    number of floating point values separated by whitespace (spaces or tabs). The number of
    expected values is determined for each input file under program control. It is an error for a
    line to contain fewer values than expected (or for any of the values to be improperly
    formatted). On the other hand, any additional information on a line beyond the last expected
    value is ignored.

    Header lines
    ------------

    It is recommended that the header of the input file includes column information in the format
    described below. This provides formal documentation about the contents of the file and
    specifies the units used for the values in each column. If there is no column information in
    the file (i.e. none of the header lines match the syntax decribed below), the default units
    are used as specified by the program (i.e. the client class invoking TextInFile).

    For example, a two-column input file might have the following header:

        # My personal SED written from Python
        # column 1: wavelength (Angstrom)
        # column 2: specific luminosity (W/Hz)
        #
        ... data ...

    There must be a header line for each column with the following contents from left to right:
      - the hash character indicating a header line
      - the word "column" (case insensitive)
      - the one-based column number (optional)
      - a colon
      - a description that does not contain parenthesis (optional)
      - a unit string between parenthesis (may be "(1)" or "()" for dimensionless quantities)

    Extra whitespace is allowed between the various fields. The unit string must exactly match one
    of the unit strings supported by SKIRT for the expected quantity. The column info lines must
    occur in the same order as the data columns. Extra header lines are allowed between, before,
    and after the column info lines.

    Column order
    ------------

    The columns of a resource file must be in the exact order as expected by the program (i.e. the
    client class invoking TextInFile). The columns of a user input file, which is read through the
    ColumnInFile class, are matched by name if the header names each of the expected columns, and
    must be in the expected order otherwise, as described in the documentation for the
    TextInFile::matchColumns() function. The names of the expected columns are listed in the log.
    Furthermore, some client classes offer a user-configurable \em useColumns property, which
    allows explicit or automatic column reordering, as described in the documentation for the
    TextInFile::useColumns() function.

    For a file other than a resource, the log lists the physical column from which each logical
    column is read, followed by the physical columns described in the file header that are not
    read.
*/
class TextInFile
{
    //=============== Construction - Destruction  ==================

public:
    /** The constructor opens the specified file for reading; if the file can't be opened, a
        FatalError is thrown. The constructor takes several arguments: (1) \em item specifies a
        simulation item in the hierarchy of the caller (usually the caller itself) used to retrieve
        the input file path and an appropriate logger; (2) \em filename specifies the name of the
        file, including filename extension but excluding path and simulation prefix; (3) \em
        description describes the contents of the file for use in the log message issued after the
        file is successfully opened; (4) \em resource indicates whether the file is located in the
        resources directory (true) or is a regular file located through the FilePaths::input()
        function, i.e. relative to the user input file directory (false, the default value); (5)
        \em silent, if true, suppresses the log message normally issued when the file is
        successfully opened. This is intended for callers that open a long, known series of files as
        part of a single logical operation and that issue their own single summary log message for
        the operation as a whole, rather than for every individual file. */
    TextInFile(const SimulationItem* item, const string& filename, const string& description, bool resource = false,
               bool silent = false);

    /** This function closes the file if it was not already closed. It is best to call close() or
        allow the object to go out of scope before logging other messages or starting another
        significant chunk of work. */
    void close();

    /** The destructor calls the close() function. It is best to call close() or allow the object
        to go out of scope before logging other messages or starting another significant chunk of
        work. */
    ~TextInFile();

    //====================== Other functions =======================

    /** The \em columns string argument of this function specifies how the "physical" columns in
        the file (defined by the column information in the file header) are mapped to the
        "logical" columns expected by the program (defined by the TextInFile client through
        repeated calls to the addColumn() function). Once this mapping has been established, the
        program only sees the logical ordering. In other words, the subsequent calls to the
        addColumn() function are matched to the corresponding logical columns, and the readXxx()
        functions retrieve logical columns only.

        The useColumns() function can be called at most once for each file, and such invocation
        should occur \em before the first invocation of the addColumn() function. A client that
        offers a user-configurable \em useColumns property calls this function with the value of
        that property, even if it is empty. If neither this function nor the matchColumns()
        function is called, the physical columns are taken in the order of the file.

        If the \em columns string is non-empty, the input file must contain valid column
        information in the file header, as described in the header of this class.

        <b>Matching names</b>

        The modes described below identify a physical column by the name given to it in the file
        header. A name given in the \em columns string matches a file column name if both are
        equal or, if no file column name is equal, if both are equal when case is ignored and
        underscores and hyphens are treated as spaces. The description of a logical column
        expected by the program matches a file column name in the same way or, if no file column
        name matches in either way, if the file column name is one of the following aliases, which
        must match exactly, including case: \c x, \c y, and \c z for "position x", "position y",
        and "position z"; \c vx, \c vy, and \c vz for "velocity x", "velocity y", and "velocity
        z"; \c Bx, \c By, and \c Bz for "magnetic field x", "magnetic field y", and "magnetic field
        z"; \c h for "size h"; \c T for "temperature"; and \c Z for "metallicity". A name or
        description that matches more than one file column name, in the first way in which it
        matches any, is ambiguous.

        <b>Matching by name if possible</b>

        If the \em columns string is empty, the columns are matched by name if possible, and taken
        in the order of the file otherwise, as described for the matchColumns() function.

        <b>Explicit column re-ordering</b>

        The \em columns string is interpreted as a comma-separated sequence of physical column
        names. Within each column name, consecutive white space characters are replaced by a single
        space, and white space at the start and at the end is removed. The following rules then
        apply:

        - Each physical column name in the string must match exactly one of the file column
        names, as described above, unambiguously identifying a particular physical column.

        - The order and number of the physical column names in the string must correspond to the
        order and number of logical columns expected by the program, defining a mapping between the
        physical file column ordering and the logical column ordering.

        - A given physical column name cannot occur multiple times in the string, i.e. a physical
        column can map to at most one logical column.

        - It is allowed for the file to contain physical columns that are not named in the string.

        As an exception to the above rules, the special column name "0" does not map to a column in
        the file but instead introduces a "virtual" logical column containing zero values. This
        avoids the need for including zero-value columns in the file.

        <b>Automatic column re-ordering</b>

        If the \em columns string is equal to "*" or "*0", automatic column re-ordering is
        activated. In this mode, the names provided in the file header for physical columns must
        match logical column descriptions, as described above. The following rules apply:

        - For each logical column expected by the program, the file should include a physical
        column with a matching name, in any position (allowing arbitrary physical ordering). If
        there is no such column, a fatal error is thrown if the \em columns string is "*", or a
        virtual zero column is introduced if the \em columns string is "*0".

        - It is allowed for the file to contain physical columns that do no match an expected
        logical name.

        */
    void useColumns(string columns);

    /** This function requests that the "physical" columns in the file are matched by name to the
        "logical" columns expected by the program if possible, and taken in the order of the file
        otherwise. It is intended for a client that does not offer a user-configurable \em
        useColumns property, and has the same effect as calling the useColumns() function with an
        empty string, except that error messages do not refer to that property. It should be
        called \em before the first invocation of the addColumn() function. The following rules
        apply, where names match as described for the useColumns() function:

        - If the file contains column information, and the description of each logical column
        matches exactly one file column name, without any physical column being matched more than
        once, the columns are assigned as for automatic column re-ordering (see the useColumns()
        function). If the resulting order differs from the order of the file, a message in the
        log says so.

        - Otherwise, the physical columns are taken in the order of the file. If the file contains
        column information, a fatal error is thrown if a file column name matches the description
        of a logical column other than the one its column is taken for, because the columns of the
        file are then most likely not in the expected order.

        - If the file contains no column information, a warning is logged, because neither the
        order nor the units of the columns can be verified. There is no warning if all columns
        expected by the program are dimensionless. */
    void matchColumns();

    /** This function (virtually) adds a new column to the text file, characterized by the given
        description and unit information. The \em description argument is used only for logging
        purposes. The \em quantity argument specifies the physical quantity represented by the
        column. It must match one of the quantity strings supported by the Units system, or one of
        the special quantity strings recognized by this class (see below). The \em defaultUnit
        argument specifies the default unit string, which is used in case the input file does not
        contain column information.

        In addition to the quantity strings supported by the Units system, this function supports
        the following special quantity strings.

        - The empty string (the default argument value): indicates a dimensionless quantity; the
        default unit must be the empty string as well.

        - The string "specific": indicates a quantity that represents a specific luminosity per
        unit of wavelength, frequency or energy with arbitrary scaling because the values will be
        normalized by the client after being read. The function determines the unit style (per
        wavelength, frequency or energy) based on the units given in the file header or the default
        units. The values are always converted to "per wavelength" style assuming a wavelength
        given by the value of the first column described as "wavelength". The program must add
        that column before the column with the specific quantity, but the two columns can occur in
        any order in the file. The values will remain scaled with some arbitrary
        wavelength-independent constant.

        The function looks for and, if present, reads the header information line corresponding to
        this column. The unit information from the header is stored with the information provided
        by the function arguments for later use. */
    void addColumn(const string& description, const string& quantity = string(), string defaultUnit = string());

    /** This function reads the next row from a column text file and stores the resulting values in
        the array passed to the function by reference. The function first skips empty lines and
        lines starting with a hash character, and then reads a single text line containing data
        values separated by white space.

        The number of expected values corresponds to the number of columns in the file, which is
        determined by repeated calls to the addColumn() function. If the data line contains fewer
        values than expected, or if any of the values is improperly formatted for a floating point
        number, the function throws a FatalError (the size and contents of the \em values array are
        undefined). Any additional information on the line beyond the last expected value is
        ignored.

        If a row was successfully read, the input values are converted from the input units (as
        specified in the file header or using the default given in the addColumn() function) to
        SKIRT-internal units. Finally, the \em values array is set to the appropriate length, the
        converted input values are stored into it in column order, and the function returns true.

        If the end of the file is reached before a row can be read, the function returns false and
        the size and contents of the \em values array are undefined.

        If no columns have been declared, the function reads the next data line without
        interpreting its contents, sets the \em values array to zero length, and returns true. This
        allows a client to read the structure of a file while ignoring the data, for example the
        tree structure of an adaptive mesh file (see the readNonLeaf() function). */
    bool readRow(Array& values);

    /** This is a specialty function intended for use by the AdaptiveMeshSnapshot class when
        importing an adaptive mesh text column file. The function attempts to read a line
        containing a nonleaf node specification. Such a line starts with an exclamation mark, which
        must be followed by three positive integers (one subdivision specifier for each dimension).

        If the next line (after skipping comments and empty lines) starts with an exclamation mark,
        the function processes it as a nonleaf node specification. If this is successful, the
        function stores the parsed specifiers in the arguments and returns true. If the line cannot
        be parsed, or if one of the specifiers is not positive, a fatal error is thrown.

        If the next line (after skipping comments and empty lines) does not start with an
        exclamation mark, the contents of the function arguments is undefined and the function
        returns false. In this case, the function has not consumed any information other than
        comments and white space. The file cursor is left just before the next regular line (i.e. a
        line not starting with an exclamation mark), or at the end of the file. */
    bool readNonLeaf(int& nx, int& ny, int& nz);

    /** This variadic template function reads the next row from a column text file and stores the
        resulting values in the variables passed to the function by reference. For example:

        \verbatim
        double a,b,c,d;
        bool success = in.readRow(a,b,c,d);  // reads a row from a file with 4 columns
        \endverbatim

        This function behaves just like the readRow(Array&) version. The number of arguments
        must match the number of columns in the file. */
    template<typename... Values, typename = std::enable_if_t<CompileTimeUtils::isFloatArgList<Values...>()>>
    bool readRow(Values&... values)
    {
        Array result;
        bool success = readRow(result);
        if (success) assignValues(0, result, values...);
        return success;
    }

    /** This function reads all rows from a column text file (from the current position until the
        end of the file), and returns the resulting values as a vector of row arrays. For each row,
        this function behaves just like readRow(Array&). */
    vector<Array> readAllRows();

    /** This function reads all rows from a column text file (from the current position until the
        end of the file), transposes the data repesentation from rows into columns, and returns the
        resulting values as a vector of column arrays. For each row, this function behaves just
        like readRow(Array&). */
    vector<Array> readAllColumns();

    /** This function reads all rows from a column text file (from the current position until the
        end of the file), transposes the data repesentation from rows into columns, and stores the
        resulting column arrays in the variables passed to the function by reference. For each row,
        this function behaves just like readRow(Array&). */
    template<typename... Columns, typename = std::enable_if_t<sizeof...(Columns) != 0>>
    void readAllColumns(Columns&... columns)
    {
        auto result = readAllColumns();
        assignColumns(0, result, columns...);
    }

    //======================== Private helpers for reading ========================

private:
    // recursively assign values from Array to double& arguments; used in variadic readRow()
    template<typename... Values>
    static inline void assignValues(size_t index, const Array& result, double& value, Values&... values)
    {
        value = result[index];
        assignValues(index + 1, result, values...);
    }
    static inline void assignValues(size_t /*index*/, const Array& /*result*/) {}

    // recursively assign columns from vector to Array& arguments; used in variadic readAllColumns()
    template<typename... Columns>
    static inline void assignColumns(size_t index, vector<Array>& result, Array& column, Columns&... columns)
    {
        column = std::move(result[index]);
        assignColumns(index + 1, result, columns...);
    }
    static inline void assignColumns(size_t /*index*/, vector<Array>& /*result*/) {}

    //======================== Data Members ========================

private:
    Log* _log{nullptr};     // the logger
    std::ifstream _in;      // the text input stream
    InputColumns _columns;  // the physical columns in the file and the logical columns expected by the program
    string _filepath;       // the path of the file, for use in error messages

    bool _hasTextOpen{false};  // true if the file is currently open
    bool _isResource{false};   // true if the file is a resource (as opposed to a user input file)
};

////////////////////////////////////////////////////////////////////

#endif
