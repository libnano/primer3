#!/usr/bin/perl
# Test driver for the functions that create a seq_lib from sequences in memory.
#
# Runs ../src/seq_lib_test, which prints one line per check.
#
# ======================================================================
# (c) Copyright 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008,
#  2010,2011,2012
# Whitehead Institute for Biomedical Research, Steve Rozen, 
# Andreas Untergasser and Helen Skaletsky
# All rights reserved.
# 
#   This file is part of the primer3 suite.
#
#   The primer3 suite is free software; you can
#   redistribute them and/or modify them under the terms of the GNU
#   General Public License as published by the Free Software Foundation;
#   either version 2 of the License, or (at your option) any later
#   version.
#
#   This software is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this file (file gpl-2.0.txt in the source distribution); if
#   not, write to the Free Software Foundation, Inc., 51 Franklin St,
#   Fifth Floor, Boston, MA 02110-1301 USA
# 
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
# LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
# A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
# OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
# SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
# LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
# DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
# THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE

use warnings 'all';
use strict;
use Getopt::Long;

my %args;
if (!GetOptions(\%args, 'windows', 'valgrind')) {
    print "Usage: perl seq_lib_test.pl [ --windows ] [ --valgrind ]\n";
    exit 1;
}

my $exe = '../src/seq_lib_test';
$exe = '..\\src\\seq_lib_test.exe' if $args{'windows'};
die "Cannot execute $exe" unless -x $exe;

print "\n\nTESTING seq_lib functions\n\n";

my $prefix = '';
if ($args{'valgrind'}) {
    $prefix = "valgrind -q --leak-check=full --error-exitcode=9 ";
}
my $ok = system("$prefix$exe not_for_production.lib") == 0;

print $ok ? "Passed all tests - [OK]\n\n\n"
          : "At least one test failed - [FAILED]\n\n\n";
exit($ok ? 0 : 1);
