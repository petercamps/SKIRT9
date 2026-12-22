/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef INPUTCOLUMNS_HPP
#define INPUTCOLUMNS_HPP

#include "Array.hpp"
class Log;
class Units;

////////////////////////////////////////////////////////////////////

/** An instance of the InputColumns class keeps track of the columns of a table being read from an
    input file, independently of the format of that file. It is a helper for the TextInFile and
    ColumnInFile classes, which read the actual data from a column text file or from a text column
    file bundle in an HDF5 file, and it ensures that both formats are handled in the same way.

    The class distinguishes between the "physical" columns in the file, as described by the
    information in the file (the column information lines in the header of a text file, or the
    datasets in a bundle), and the "logical" columns expected by the program. The client first
    registers the physical columns, in the order in which they occur in the file, by calling the
    addFileColumn() function. It then calls the useColumns() function (optionally) and the
    addColumn() function for each logical column, in the same way as described for the functions
    with the same name in the TextInFile class, and it calls the finishColumns() function before
    reading any data. For each logical column, this class determines the corresponding physical
    column, verifies the units, and determines the conversion from the input units to internal
    SKIRT units. Finally, when reading the data, the client uses the logicalIndices() function to
    map physical to logical columns, and the converted() or convertColumn() functions, followed by
    the convertSpecific() function, to convert the values to internal units. */
class InputColumns
{
    //================= Construction - Destruction =================

public:
    /** The constructor receives the units system used to verify and convert the input units, and
        the logger used to log the information on each logical column, which may be the null
        pointer if this information should not be logged. The last argument describes the origin
        of the information on the physical columns, for use in error messages; for example "file
        header" or "bundle". */
    InputColumns(Units* units, Log* log, string source);

    //==================== Declaring the columns ===================

public:
    /** This function registers the next physical column in the file, with the specified name and
        unit string. The name is the description of the column given in the file, with consecutive
        white space characters replaced by a single space and without white space at the start
        and at the end. */
    void addFileColumn(const string& name, const string& unit);

    /** This function registers the next physical column in the file, with the specified name, for
        a file that does not specify the unit of the column. The values in the column are then
        assumed to be in the default unit specified by the program. */
    void addFileColumn(const string& name);

    /** This function specifies a mapping between the physical columns and the logical columns, as
        described for the TextInFile::useColumns() function. */
    void useColumns(string columns);

    /** This function requests matching the columns by name if possible, as described for the
        TextInFile::matchColumns() function. */
    void matchColumns();

    /** This function adds the next logical column, as described for the TextInFile::addColumn()
        function. If the columns are to be matched by name if possible, as requested by calling
        the matchColumns() function or the useColumns() function with an empty string, the column
        is processed by the finishColumns() function, because the decision requires all logical
        columns. */
    void addColumn(const string& description, const string& quantity, const string& defaultUnit);

    /** This function completes the declaration of the logical columns; the client calls it after
        the last call to the addColumn() function and before reading any data. Further calls have
        no effect. If the columns are to be matched by name if possible, the function determines
        the mapping and processes the logical columns, as described for the TextInFile::useColumns()
        function; for a file without column information, it logs a warning that names the
        specified file path, unless all logical columns are dimensionless. In all cases, the
        function then logs the physical columns that do not correspond to any logical column, if
        column information is being logged. */
    void finishColumns(const string& filePath);

    //===================== Reading the columns ====================

public:
    /** This constant is used as an index value to indicate the absence of a column. */
    static constexpr size_t noIndex = 999999;

    /** This function returns the number of logical columns added so far. */
    size_t numLogicalColumns() const { return _numLogCols; }

    /** This function returns true if at least one of the logical columns is a virtual column
        containing zero values, i.e. a column that does not correspond to a physical column. */
    bool hasZeroColumns() const { return _haveZeroCols; }

    /** This function returns a list with an item for each physical column that must be read, in
        the order in which these columns occur in the file. The list is shorter than the number of
        physical columns if the last physical columns are not needed. Each item provides the
        zero-based index of the logical column that corresponds to the physical column, or the
        value InputColumns::noIndex if the physical column is not needed. */
    const vector<size_t>& logicalIndices() const { return _logColIndices; }

    /** This function converts the specified value, read from the physical column that corresponds
        to the logical column with the specified zero-based index, from input units to internal
        units, and returns the result. The conversion of a "specific" quantity may depend on the
        wavelength in the same row, which possibly has not yet been read. The client must
        therefore call the convertSpecific() function after converting all values in the row. */
    double converted(size_t logicalIndex, double value) const
    {
        const ColumnInfo& col = _colv[logicalIndex];
        if (col.convPower != 1.) value = pow(value, col.convPower);
        return value * col.convFactor;
    }

    /** This function completes the conversion of the "specific" quantities in a row, if there are
        any. The argument provides the values for the logical columns in the row, which must all
        have been converted by the converted() function. */
    void convertSpecific(Array& row) const
    {
        for (size_t logicalIndex : _specificIndices)
        {
            const ColumnInfo& col = _colv[logicalIndex];
            row[logicalIndex] *= pow(row[col.waveIndex], col.waveExponent);
        }
    }

    /** This function converts all values in the specified array, read from the physical column
        that corresponds to the logical column with the specified zero-based index, from input
        units to internal units. The function performs exactly the same calculation as the
        converted() function does for a single value. The client must call the convertSpecific()
        function after converting all columns. */
    void convertColumn(size_t logicalIndex, Array& values) const;

    /** This function completes the conversion of the "specific" quantities in a set of columns, if
        there are any. The argument provides the arrays with the values for each of the logical
        columns, which must all have been converted by the convertColumn() function. The function
        performs exactly the same calculation as the function with the same name does for a single
        row. */
    void convertSpecific(vector<Array>& columns) const;

    //======================== Private helpers ========================

private:
    /** This function processes the next logical column: it determines the corresponding physical
        column, verifies the units, and logs the column information if requested. */
    void addColumnNow(const string& description, const string& quantity, const string& defaultUnit);

    /** This function returns the zero-based index in the column info list of the column with a
        file name that matches the given name, or an error value if there is no such column or if
        there are multiple such columns. A file name matches if it equals the given name or, if no
        file name does, if it equals the given name when case is ignored and underscores and
        hyphens are treated as spaces. If \em aliases is true and no file name matches in either
        way, a file name also matches if it is an alias for the given name, as described for the
        TextInFile::useColumns() function. */
    size_t indexForName(const string& name, bool aliases) const;

    /** This function verifies, before the logical columns are processed in the order of the file,
        that no physical column has a file name that matches the description of another logical
        column than the one it corresponds to, and throws a fatal error if one does. */
    void verifyColumnOrder() const;

    /** This function returns the logical index of the first logical column that is described as
        "wavelength" and that logically precedes the current column, or the error value if there is
        no such column. The order of the corresponding physical columns does not matter. */
    size_t waveIndexForSpecificQuantity() const;

    //======================== Data Members ========================

private:
    Units* _units{nullptr};  // the units system
    Log* _log{nullptr};      // the logger for column information, or null if this information is not logged
    string _source;          // the origin of the information on the physical columns, for use in error messages

    // private type to store column info
    class ColumnInfo
    {
    public:
        size_t physColIndex{0};  // one-based physical index of this column in the file
        string title;            // description specified in the file, used to remap columns
        string description;      // official description provided by the program
        string quantity;         // quantity, provided by the program
        string unit;             // unit, provided by the program or specified in the file
        bool hasFileUnit{true};  // false if the file has information on this column but does not specify its unit
        double convFactor{1.};   // unit conversion factor from input to internal
        double convPower{1.};    // unit conversion power (exponent) from input to internal
        int waveExponent{0};     // wavelength exponent for converting "specific" quantities
        size_t waveIndex{0};     // zero-based logical index of wavelength column for converting "specific" quantities
    };

    // private type to store a logical column whose processing is postponed until finishColumns() is called
    struct PendingColumn
    {
        string description;
        string quantity;
        string defaultUnit;
    };

    bool _hasFileInfo{false};    // becomes true if the file has column info
    bool _hasProgInfo{false};    // becomes true if the program has added at least one column
    bool _hasOption{false};      // becomes true if the client calls useColumns(), i.e. offers the corresponding option
    bool _matchByName{false};    // becomes true if the columns are to be matched by name if possible
    bool _doAutoCols{false};     // becomes true if the columns are assigned automatically by name
    bool _allowZeroCols{false};  // becomes true if the automatic column assignment allows zero columns
    bool _haveZeroCols{false};   // becomes true if there is at least one (explicit or automatic) virtual zero column
    bool _hasFinished{false};    // becomes true when finishColumns() has been called

    vector<ColumnInfo> _colv;  // info for each column, derived from file info and/or program info
    size_t _numLogCols{0};     // number of logical columns, or number of program columns added so far

    vector<string> _fileColumnLabels;  // file name and unit of each physical column, for logging unused columns
    vector<PendingColumn> _pendingv;   // logical columns to be processed by finishColumns()

    vector<size_t> _logColIndices;    // zero-based index into _colv for each physical column to be read
    vector<size_t> _specificIndices;  // zero-based index into _colv for each column converted using the wavelength
};

////////////////////////////////////////////////////////////////////

#endif
