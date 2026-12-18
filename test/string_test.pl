#!/usr/bin/perl
# Test driver for read_boulder_record_from_string().
#
# Runs ../src/read_string_test on inputs of p3test.pl. The program reads
# them from a string instead of a file, so it must print the expected
# output of primer3_core.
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

# An input name of p3test.pl and the expected exit status
my @TESTS = (
    ['primer_defaults', 0],    # no PRIMER_ tags: PRIMER_EXPLAIN_FLAG=1
    ['primer_check', 0],
    ['primer_windows_newlines', 0],
    ['primer_syntax', 0],
    ['primer_seq_err_nonfatal', 0],
    ['primer_first_base_index', 0],
    ['primer_task', 0],
    ['primer_mispriming', 0],
    ['long_seq', 0],           # lines that need a larger buffer
);

my %args;
if (!GetOptions(\%args, 'windows', 'valgrind')) {
    print "Usage: perl string_test.pl [ --windows ] [ --valgrind ]\n";
    exit 1;
}

my $exe = '../src/read_string_test';
$exe = '..\\src\\read_string_test.exe' if $args{'windows'};
die "Cannot execute $exe" unless -x $exe;

my $all_ok = 1;
print "\n\nTESTING read_boulder_record_from_string()\n\n";

for my $test (@TESTS) {
    my ($name, $exit) = @$test;
    my $prefix = '';
    my $log = "string_$name.vg";
    if ($args{'valgrind'}) {
        unlink $log;
        $prefix = "valgrind --leak-check=yes --show-reachable=yes --log-file=$log ";
    }
    print "$name... ";
    my $tmp = "string_$name.tmp";
    unlink $tmp;
    system("$prefix$exe ${name}_input > $tmp");
    if ($? != $exit << 8) {
        report(0, 'incorrect exit code ' . ($? >> 8));
        next;
    }
    if ($args{'valgrind'} && !valgrind_ok($log)) {
        report(0, "valgrind errors, see $log");
        next;
    }
    report(read_lines("${name}_output") eq read_lines($tmp),
           "${name}_output and $tmp differ");
}

# The last record must end with '=', as in a file
print "missing_end... ";
open(my $fh, '>', 'string_missing_end_input.tmp') or die $!;
print $fh "SEQUENCE_ID=x\nPRIMER_NUM_RETURN=1";
close($fh);
my $out = `$exe string_missing_end_input.tmp`;
my $status = $? >> 8;
report($status == 4
       && $out =~ /PRIMER_ERROR=Final record not terminated by '='/,
       "exit code $status, output: $out");

print "empty... ";
open($fh, '>', 'string_empty_input.tmp') or die $!;
close($fh);
$out = `$exe string_empty_input.tmp`;
$status = $? >> 8;
report($status == 3 && $out eq '', "exit code $status, output: $out");

print "independent settings... ";
report(system("$exe --independent") == 0,
       "the settings of one record changed those of the next");

print $all_ok ? "Passed all tests - [OK]\n\n\n"
              : "At least one test failed - [FAILED]\n\n\n";
exit($all_ok ? 0 : 1);

sub report {
    my ($ok, $message) = @_;
    if ($ok) {
        print "[OK]\n";
    } else {
        print "$message [FAILED]\n";
        $all_ok = 0;
    }
}

# The content of a file with \n line ends, '' if it cannot be read
sub read_lines {
    my ($file) = @_;
    open(my $in, '<', $file) or return '';
    local $/;
    my $text = <$in>;
    close($in);
    $text = '' if !defined $text;
    $text =~ s/\r\n/\n/g;
    return $text;
}

sub valgrind_ok {
    my ($file) = @_;
    my $text = read_lines($file);
    return $text =~ /ERROR SUMMARY: 0 errors/
        && $text !~ /(definitely|possibly) lost: [1-9]/;
}
