use strict;
use warnings;
use File::Basename qw(basename);
use File::Copy;

my $cmd_string = join (" ",@ARGV);
my $results = `$cmd_string`;
my @files = split("\n",$results);
my $fileNameOut = $ARGV[6];

foreach my $thisLine (@files)
{
    if ($thisLine =~ /Created\s+(.+?)\s*$/)
    {
        my $created = $1;
        $created =~ s/^["']//;
        $created =~ s/["']$//;
        my $source = (-e $created) ? $created : basename($created);
        move($source,$fileNameOut);
        exit(0);
    }
    else
    {
        print $thisLine,"\n";
    }
}
