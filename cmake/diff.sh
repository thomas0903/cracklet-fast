#!/bin/bash

executable=
name=
envi=
reference=

while :
do
    case "$1" in
	-e)
	    executable=$2
	    shift 2
	    ;;
	-E)
	    envi="$2"
	    shift 2
	    ;;
	-r)
	    reference="$2"
	    shift 2
	    ;;
	-n)
	    name="$2"
	    shift 2
	    ;;
	--) # End of all options
	    shift
	    break
	    ;;
	-*)
	    echo "Error: Unknown option: $1" >&2
	    show_help
	    exit 1
	    ;;
	*) #No more options
	    break
	    ;;
    esac
done
	
_args=$@

if [ -n "${envi}" ]; then
    source ${envi}
fi

# The test fails if the program exits with a non-zero status (this includes
# a crash or an abort) or if its output differs from the reference.
status=0

if [ -n "${executable}" ]; then
    ./${executable}
    status=$?
    if [ ${status} -ne 0 ]; then
        echo "${executable} exited with status ${status}" >&2
    fi
fi

if [ -n "${reference}" ]; then
    ./${name} > ${name}.lastout 2> ${name}.errout
    program_status=$?
    if [ ${program_status} -ne 0 ]; then
        echo "${name} exited with status ${program_status}, its stderr was:" >&2
        cat ${name}.errout >&2
        status=${program_status}
    fi
    diff -w ${name}.lastout ${reference} || status=1
fi

exit ${status}
