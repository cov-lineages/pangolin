#!/usr/bin/env python3
import subprocess
import shlex
import os
import sys
from pangolin.utils.log_colours import green,cyan,red
import importlib


def which(dependency):
    try:
        subprocess.check_output(["which", dependency])
        return True
    except subprocess.CalledProcessError:
        return False

def check_module(module, missing):
    try:
        importlib.import_module(module)
    except ImportError:
        missing.append(module)

def check_this_dependency(dependency,missing):
    check = which(dependency)

    if not check:
        missing.append(dependency)

def gofasta_major_version():
    """
    Returns the major version of the installed gofasta (e.g. 2 for "gofasta version 2.0.0"),
    or None if it cannot be determined.
    """
    try:
        output = subprocess.run(["gofasta", "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                check=True, encoding="utf-8").stdout
        return int(output.strip().split()[-1].lstrip("v").split(".")[0])
    except (OSError, subprocess.CalledProcessError, ValueError, IndexError):
        return None

def gofasta_toma_options(trim_start, trim_end, threads, reference):
    """
    Options for `gofasta sam toMultiAlign` to keep reference positions trim_start..trim_end
    (1-based, inclusive) and pad the trimmed ends with Ns.
    gofasta 2.0 replaced --reference/--trim/--trimstart/--trimend with --start/--end (1-based)
    and -t with -T, so build the options for whichever version is installed.
    """
    major = gofasta_major_version()
    if major is not None and major < 2:
        # gofasta 1.x: --trimstart is 0-based, --trimend is the (exclusive) 0-based end
        return (f"-t {threads} --reference {shlex.quote(reference)} "
                f"--trimstart {trim_start - 1} --trimend {trim_end} --trim --pad")
    return f"-T {threads} --start {trim_start} --end {trim_end} --pad"

def check_dependencies(dependency_list, module_list, usher_arg, cache_arg):

    missing = []

    if usher_arg:
        dependency_list.append("usher")

    if cache_arg:
        dependency_list.append("pangolin-assignment")
    
    for dependency in dependency_list:
        check_this_dependency(dependency, missing)

    for module in module_list:
        check_module(module, missing)

    if missing:
        if len(missing)==1:
            sys.stderr.write(cyan(f'Error: Missing dependency `{missing[0]}`.')+'\nPlease update your pangolin environment.\n')
            sys.exit(-1)
        else:
            dependencies = ""
            for i in missing:
                dependencies+=f"\t- {i}\n"

            sys.stderr.write(cyan(f'Error: Missing dependencies.')+f'\n{dependencies}Please update your pangolin environment.\n')
            sys.exit(-1)
    else:
        print(green("All dependencies satisfied."))

# check_dependencies()
