/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "InputColumns.hpp"
#include "FatalError.hpp"
#include "Log.hpp"
#include "StringUtils.hpp"
#include "Units.hpp"

////////////////////////////////////////////////////////////////////

namespace
{
    // Error return values for the functions below, in addition to InputColumns::noIndex
    constexpr int ERROR_NO_EXPON = 999;
    constexpr size_t ERROR_AM_INDEX = 999998;

    // This function returns the wavelength exponent needed to convert a per wavelength/frequency/energy
    // quantity to internal (per wavelength) style, given the input units, or the error value if the
    // given units are not supported by any of the relevant quantities.
    int waveExponentForSpecificQuantity(Units* unitSystem, const string& unitString)
    {
        // a list of known per wavelength / per frequency quantities and the corresponding exponents
        static constexpr const char* specificQuantities[] = {
            "wavelengthmonluminosity", "wavelengthfluxdensity", "wavelengthsurfacebrightness",
            "neutralmonluminosity",    "neutralfluxdensity",    "neutralsurfacebrightness",
            "frequencymonluminosity",  "frequencyfluxdensity",  "frequencysurfacebrightness",
            "energymonluminosity",     "energyfluxdensity",     "energysurfacebrightness"};
        constexpr size_t numQuantities = sizeof(specificQuantities) / sizeof(specificQuantities[0]);
        static constexpr int specificExponents[] = {0, 0, 0, -1, -1, -1, -2, -2, -2, -3, -3, -3};

        // loop over the list
        for (size_t q = 0; q != numQuantities; ++q)
        {
            // if this quantity supports the given unit, return the corresponding exponent
            if (unitSystem->has(specificQuantities[q], unitString)) return specificExponents[q];
        }
        return ERROR_NO_EXPON;
    }

    // This function returns the given column name in lower case, with underscores and hyphens replaced by spaces,
    // with consecutive spaces replaced by a single space, and without spaces at the start and at the end.
    string normalizedName(const string& name)
    {
        string result = StringUtils::toLower(name);
        for (char& c : result)
            if (c == '_' || c == '-') c = ' ';
        return StringUtils::squeeze(result);
    }

    // This function returns true if the given file column name is an alias for the given program column description.
    // An alias must match exactly, including case.
    bool isAlias(const string& name, const string& description)
    {
        static constexpr std::pair<const char*, const char*> aliases[] = {
            {"x", "position x"},        {"y", "position y"},  {"z", "position z"},        {"vx", "velocity x"},
            {"vy", "velocity y"},       {"vz", "velocity z"}, {"Bx", "magnetic field x"}, {"By", "magnetic field y"},
            {"Bz", "magnetic field z"}, {"h", "size h"},      {"T", "temperature"},       {"Z", "metallicity"}};
        for (const auto& [alias, aliased] : aliases)
            if (name == alias && description == aliased) return true;
        return false;
    }

    // This function returns true if the given file column name matches the given program column description
    // in any of the ways allowed for automatic column assignment.
    bool matchesDescription(const string& name, const string& description)
    {
        return name == description || normalizedName(name) == normalizedName(description) || isAlias(name, description);
    }
}

////////////////////////////////////////////////////////////////////

InputColumns::InputColumns(Units* units, Log* log, string source) : _units(units), _log(log), _source(std::move(source))
{}

////////////////////////////////////////////////////////////////////

void InputColumns::addFileColumn(const string& name, const string& unit)
{
    // add a default-constructed ColumnInfo record to the list
    _colv.emplace_back();

    // remember the description and the units specified in the file
    _colv.back().physColIndex = _colv.size();  // one-based column index
    _colv.back().unit = unit;
    _colv.back().title = name;
    _fileColumnLabels.push_back(name + " (" + unit + ")");
    _hasFileInfo = true;
}

////////////////////////////////////////////////////////////////////

void InputColumns::addFileColumn(const string& name)
{
    addFileColumn(name, string());
    _colv.back().hasFileUnit = false;
    _fileColumnLabels.back() = name;
}

////////////////////////////////////////////////////////////////////

size_t InputColumns::indexForName(const std::string& name, bool aliases) const
{
    // try the ways of matching in order of decreasing strictness, and stop at the first one that finds a column
    string normalized = normalizedName(name);
    for (int level = 0; level != (aliases ? 3 : 2); ++level)
    {
        size_t result = noIndex;
        size_t index = 0;
        for (const ColumnInfo& col : _colv)
        {
            bool matches = level == 0   ? col.title == name
                           : level == 1 ? normalizedName(col.title) == normalized
                                        : isAlias(col.title, name);
            if (matches)
            {
                if (result != noIndex) return ERROR_AM_INDEX;
                result = index;
            }
            index++;
        }
        if (result != noIndex) return result;
    }
    return noIndex;
}

////////////////////////////////////////////////////////////////////

void InputColumns::verifyColumnOrder() const
{
    for (size_t index = 0; index != _colv.size(); ++index)
    {
        const string& title = _colv[index].title;
        if (index < _pendingv.size() && matchesDescription(title, _pendingv[index].description)) continue;
        for (size_t other = 0; other != _pendingv.size(); ++other)
        {
            if (other != index && matchesDescription(title, _pendingv[other].description))
                throw FATALERROR("Column " + std::to_string(index + 1) + " in " + _source + " is named '" + title
                                 + "', which matches expected column " + std::to_string(other + 1) + " ("
                                 + _pendingv[other].description + "); correct the order or the names of the columns"
                                 + (_hasOption ? ", or set the useColumns option" : ""));
        }
    }
}

////////////////////////////////////////////////////////////////////

size_t InputColumns::waveIndexForSpecificQuantity() const
{
    for (size_t index = 0; index + 1 < _numLogCols; ++index)
    {
        if (_colv[index].description == "wavelength") return index;
    }
    return noIndex;
}

////////////////////////////////////////////////////////////////////

void InputColumns::useColumns(string columns)
{
    // verify that program columns have not yet been added
    if (_hasProgInfo) throw FATALERROR("Program columns were declared before requesting column remapping");

    // an empty columns string requests matching the columns by name if possible
    _hasOption = true;
    columns = StringUtils::squeeze(columns);
    if (columns.empty())
    {
        matchColumns();
        return;
    }

    // verify that file contains column info
    if (!_hasFileInfo) throw FATALERROR("Requesting logical columns but there is no column info in " + _source);

    // automatic column assignment happens in addColumn() because we don't have the required information here
    if (columns == "*" || columns == "*0")
    {
        _doAutoCols = true;
        if (columns == "*0") _allowZeroCols = true;
        return;
    }

    // establish the logical column info list
    vector<ColumnInfo> newcolv;
    for (const string& name : StringUtils::split(columns, ","))
    {
        string sname = StringUtils::squeeze(name);

        // handle virtual zero column
        if (sname == "0")
        {
            // add a default-constructed ColumnInfo record; physColIndex remains zero to indicate virtual zero column
            newcolv.emplace_back();
            _haveZeroCols = true;
        }
        // handle regular physical column
        else
        {
            size_t index = indexForName(sname, false);
            if (index == noIndex)
                throw FATALERROR("No column description in " + _source + " matches logical name '" + sname + "'");
            if (index == ERROR_AM_INDEX)
                throw FATALERROR("Multiple column descriptions in " + _source + " match logical name '" + sname + "'");

            // copy the appropriate ColumnInfo record
            newcolv.emplace_back(_colv[index]);
        }
    }

    // replace the column info list
    _colv = newcolv;
}

////////////////////////////////////////////////////////////////////

void InputColumns::matchColumns()
{
    // verify that program columns have not yet been added
    if (_hasProgInfo) throw FATALERROR("Program columns were declared before requesting column matching");

    // the decision requires all logical columns, so it is taken in finishColumns()
    _matchByName = true;
}

////////////////////////////////////////////////////////////////////

void InputColumns::addColumn(const string& description, const string& quantity, const string& defaultUnit)
{
    if (_hasFinished) throw FATALERROR("Program columns were declared after reading from the input file");

    // when matching the columns by name if possible, postpone the decision until all logical columns are known
    if (_matchByName)
    {
        _hasProgInfo = true;
        _pendingv.push_back({description, quantity, defaultUnit});
    }
    else
    {
        addColumnNow(description, quantity, defaultUnit);
    }
}

////////////////////////////////////////////////////////////////////

void InputColumns::finishColumns(const string& filePath)
{
    if (_hasFinished) return;
    _hasFinished = true;

    // process the logical columns whose processing was postponed
    if (_matchByName)
    {
        // without column information, the columns can only be taken in the order of the file;
        // the warning would not be meaningful for a file that holds just dimensionless values
        if (!_hasFileInfo)
        {
            bool hasUnits = std::any_of(_pendingv.begin(), _pendingv.end(),
                                        [](const PendingColumn& pending) { return !pending.quantity.empty(); });
            if (_log && hasUnits)
                _log->warning("Input file " + filePath
                              + " has no column information; assuming the expected column order and the default units");
        }
        // otherwise, determine whether each logical column matches a different physical column by name
        else if (!_pendingv.empty())
        {
            vector<size_t> indices;
            for (const PendingColumn& pending : _pendingv)
            {
                size_t index = indexForName(StringUtils::squeeze(pending.description), true);
                if (index == noIndex || index == ERROR_AM_INDEX
                    || std::find(indices.begin(), indices.end(), index) != indices.end())
                    break;
                indices.push_back(index);
            }

            // if so, assign the columns automatically by name, and mention it if the order differs from the file
            if (indices.size() == _pendingv.size())
            {
                _doAutoCols = true;
                for (size_t logicalIndex = 0; logicalIndex != indices.size(); ++logicalIndex)
                {
                    if (indices[logicalIndex] != logicalIndex)
                    {
                        if (_log) _log->info("  Matching the columns by name");
                        break;
                    }
                }
            }
            // if not, the columns are taken in the order of the file, so verify that no names contradict this order
            else
            {
                verifyColumnOrder();
            }
        }

        for (const PendingColumn& pending : _pendingv)
            addColumnNow(pending.description, pending.quantity, pending.defaultUnit);
        _pendingv.clear();
    }

    // log the physical columns that do not correspond to a logical column
    if (_log)
    {
        for (size_t physIndex = 0; physIndex != _fileColumnLabels.size(); ++physIndex)
        {
            if (physIndex >= _logColIndices.size() || _logColIndices[physIndex] == noIndex)
                _log->info("  Ignored column " + std::to_string(physIndex + 1) + ": " + _fileColumnLabels[physIndex]);
        }
    }
}

////////////////////////////////////////////////////////////////////

void InputColumns::addColumnNow(const string& description, const string& quantity, const string& defaultUnit)
{
    _hasProgInfo = true;

    // in case of automatic column assignment, find the intended column and move it to the correct place
    if (_doAutoCols)
    {
        string sdescription = StringUtils::squeeze(description);
        size_t index = indexForName(sdescription, true);
        if (index == noIndex)
        {
            if (_allowZeroCols)
            {
                // insert a default-constructed record; physColIndex remains zero to indicate virtual zero column
                _colv.emplace(_colv.begin() + _numLogCols);
                _haveZeroCols = true;
            }
            else
                throw FATALERROR("No column description in " + _source + " matches '" + sdescription + "'");
        }
        else if (index == ERROR_AM_INDEX)
            throw FATALERROR("Multiple column descriptions in " + _source + " match '" + sdescription + "'");
        else if (index < _numLogCols)
            throw FATALERROR("Program requests multiple columns with same description '" + sdescription + "'");
        else if (index > _numLogCols)
            std::swap(_colv[index], _colv[_numLogCols]);
    }
    // if the file has no column info at all, add a default record for this column
    else if (!_hasFileInfo)
    {
        _colv.emplace_back();
        _colv.back().physColIndex = _numLogCols + 1;
        _colv.back().unit = defaultUnit;
    }
    // otherwise verify that there is a column specification to match this program column
    else
    {
        if (_numLogCols + 1 > _colv.size())
            throw FATALERROR("No column info in " + _source + " for column " + std::to_string(_numLogCols + 1));
    }

    // get a writable reference to the column record being handled, and increment the program column index
    ColumnInfo& col = _colv[_numLogCols++];

    // store the programmatically provided information in the record;
    // the unit is already stored, unless the file has information on the column but does not specify its unit
    col.description = description;
    col.quantity = quantity;
    if (!col.hasFileUnit) col.unit = defaultUnit;

    // if this is not a virtual zero column, verify units and add physical to logical column mapping
    if (col.physColIndex)
    {
        // verify units and determine conversion factor for this column;
        // error messages on the units refer to the column in the file, which may differ from the program column
        if (col.quantity.empty())  // dimensionless quantity
        {
            if (!col.unit.empty() && col.unit != "1")
                throw FATALERROR("Invalid units (" + col.unit + ") for dimensionless quantity in column "
                                 + std::to_string(col.physColIndex));
            col.unit = "1";
        }
        else if (col.quantity == "specific")  // arbitrarily scaled value per wavelength or per frequency
        {
            col.waveExponent = waveExponentForSpecificQuantity(_units, col.unit);
            if (col.waveExponent == ERROR_NO_EXPON)
                throw FATALERROR("Invalid units (" + col.unit + ") for quantity '" + col.description + "' in column "
                                 + std::to_string(col.physColIndex));
            if (col.waveExponent)
            {
                col.waveIndex = waveIndexForSpecificQuantity();
                if (col.waveIndex == noIndex)
                    throw FATALERROR("Program requests no wavelength column before column "
                                     + std::to_string(_numLogCols) + " (" + col.description
                                     + "), which is needed to convert units " + col.unit);
                _specificIndices.push_back(_numLogCols - 1);
            }
        }
        else
        {
            if (!_units->has(col.quantity, col.unit))
                throw FATALERROR("Invalid units (" + col.unit + ") for quantity '" + col.quantity + "' in column "
                                 + std::to_string(col.physColIndex));
            double offset;  // all SKIRT units have a zero offset
            std::tie(col.convFactor, col.convPower, offset) = _units->def(col.quantity, col.unit);
        }

        // add the physical to logical column mapping for this column
        if (_logColIndices.size() < col.physColIndex) _logColIndices.resize(col.physColIndex, noIndex);
        if (_logColIndices[col.physColIndex - 1] != noIndex)
            throw FATALERROR("Multiple logical columns (" + std::to_string(_logColIndices[col.physColIndex - 1] + 1)
                             + "," + std::to_string(_numLogCols) + ") map to the same physical column ("
                             + std::to_string(col.physColIndex) + ")");
        _logColIndices[col.physColIndex - 1] = _numLogCols - 1;
    }

    // log column information if requested
    if (_log)
    {
        string message = "  Column " + std::to_string(_numLogCols) + ": " + col.description;

        // for a regular physical column
        if (col.physColIndex)
        {
            if (!col.title.empty())
            {
                message += " <-- ";
                if (col.physColIndex != _numLogCols) message += "column " + std::to_string(col.physColIndex) + ": ";
                message += col.title;
            }
            message += " (" + col.unit + ")";
        }
        // for a virtual zero column
        else
        {
            message += " <-- 0";
        }
        _log->info(message);
    }
}

////////////////////////////////////////////////////////////////////

void InputColumns::convertColumn(size_t logicalIndex, Array& values) const
{
    for (double& value : values) value = converted(logicalIndex, value);
}

////////////////////////////////////////////////////////////////////

void InputColumns::convertSpecific(vector<Array>& columns) const
{
    for (size_t logicalIndex : _specificIndices)
    {
        const ColumnInfo& col = _colv[logicalIndex];
        const Array& wavelengths = columns[col.waveIndex];
        Array& values = columns[logicalIndex];
        size_t numRows = values.size();
        for (size_t r = 0; r != numRows; ++r) values[r] *= pow(wavelengths[r], col.waveExponent);
    }
}

////////////////////////////////////////////////////////////////////
