#!/usr/bin/perl
# Test driver for p3_output_record().
#
# Runs ../src/output_record_test on inputs of p3test.pl. The program prints
# the tags from the typed values that p3_output_record() sends, so it must
# print the expected output of primer3_core.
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

# Inputs of p3test.pl; PRIMER_ERROR is in primer_check and
# primer_seq_err_nonfatal
my @TESTS = qw(
    primer_check
    primer_task
    primer_first_base_index
    primer_internal
    primer_must_overlap_point
    primer_seq_err_nonfatal
    primer_mispriming
);

my %args;
if (!GetOptions(\%args, 'windows', 'valgrind')) {
    print "Usage: perl output_test.pl [ --windows ] [ --valgrind ]\n";
    exit 1;
}

my $exe = '../src/output_record_test';
$exe = '..\\src\\output_record_test.exe' if $args{'windows'};
die "Cannot execute $exe" unless -x $exe;

my $all_ok = 1;
print "\n\nTESTING p3_output_record()\n\n";

for my $name (@TESTS) {
    print "$name... ";
    my $tmp = "output_$name.tmp";
    unlink $tmp;
    my $log = "output_$name.vg";
    system(prefix($log) . "$exe ${name}_input > $tmp");
    if ($? != 0) {
        report(0, 'incorrect exit code ' . ($? >> 8));
        next;
    }
    next if !valgrind_checked($log);
    report(read_lines("${name}_output") eq read_lines($tmp),
           "${name}_output and $tmp differ");
}

# The values: ctx, strings, unrounded numbers, PRIMER_ERROR last
for my $name (qw(primer_check primer_task)) {
    print "values in $name... ";
    my $log = "output_check_$name.vg";
    my $out = `@{[prefix($log)]}$exe --check ${name}_input`;
    my $status = $? >> 8;
    next if !valgrind_checked($log);
    report($status == 0 && $out eq "ok\n", "exit code $status, output: $out");
}

# The callback stops the output
for my $n (1, 3, 40) {
    print "stop at tag $n... ";
    my $log = "output_stop_$n.vg";
    my $out = `@{[prefix($log)]}$exe --stop $n primer_task_input`;
    my $status = $? >> 8;
    next if !valgrind_checked($log);
    report($status == 0 && $out eq "ok\n", "exit code $status, output: $out");
}

print $all_ok ? "Passed all tests - [OK]\n\n\n"
              : "At least one test failed - [FAILED]\n\n\n";
exit($all_ok ? 0 : 1);

# The command prefix that runs valgrind with --valgrind
sub prefix {
    my ($log) = @_;
    return '' if !$args{'valgrind'};
    unlink $log;
    return "valgrind --leak-check=yes --show-reachable=yes --log-file=$log ";
}

# 1 unless --valgrind found errors, which it reports
sub valgrind_checked {
    my ($log) = @_;
    return 1 if !$args{'valgrind'};
    return 1 if valgrind_ok($log);
    report(0, "valgrind errors, see $log");
    return 0;
}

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
