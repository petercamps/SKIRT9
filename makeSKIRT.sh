#!/bin/bash
# (use "chmod +rx scriptname" to make script executable)
#
# For use on any Unix system, including Mac OS X and Linux
#
# Execute this script with "git" as default directory to
# build a release version of skirt in the "release" directory
# using your current local copy of the code
#
# By default the build uses a single thread; you can specify the
# number of parallel threads as the first command line argument
#
# The script returns a nonzero exit code if the build fails
#

# --------------------------------------------------------------------

# Look for cmake in the default path; exit with an error if we don't find it
CMAKEPATH="$(which cmake)"
if [ "$CMAKEPATH" == "" ]
then
echo
echo Fatal error: there is no cmake in the default path
echo
exit 1
else
echo
echo Using $CMAKEPATH to generate build files
echo
fi

# Generate the build files; exit with an error if this fails
$CMAKEPATH -E make_directory ../release
if ! $CMAKEPATH -E chdir ../release $CMAKEPATH -DCMAKE_BUILD_TYPE:STRING=Release -L ../git
then
echo
echo Fatal error: cmake could not generate the build files
echo
exit 1
fi
echo

# Perform the build
make -j ${1:-1} -C ../release
STATUS=$?
echo

# Return the exit code of the build
exit $STATUS
