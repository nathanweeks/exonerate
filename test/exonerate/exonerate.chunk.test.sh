#!/bin/sh
# Test that a database of several FASTA files split into chunks
# (--querychunkid/--querychunktotal or --targetchunkid/--targetchunktotal)
# has every sequence processed exactly once, whichever side is chunked
# and whichever side exonerate scans, that no chunk hangs, and that
# a chunk can start at the start of any file.

EXONERATE="../../src/program/exonerate"

AFILE="exonerate.chunk.test.a.fasta"
BFILE="exonerate.chunk.test.b.fasta"
CFILE="exonerate.chunk.test.c.fasta"
ALLFILE="exonerate.chunk.test.all.fasta"
NOTEFILE="exonerate.chunk.test.note.fasta"
CHUNKFILE="exonerate.chunk.test.chunk.out"
OUTPUTFILE="exonerate.chunk.test.out"

clean_exit(){
    rm -f $AFILE $BFILE $CFILE $ALLFILE $NOTEFILE $CHUNKFILE $OUTPUTFILE
    exit $1
    }

# Where the timeout command is available, a hung run fails the test
# instead of stalling it.
if command -v timeout > /dev/null 2>&1
then
    TIMEOUT="timeout 30"
else
    TIMEOUT=""
fi

# Four sequences in three files of different sizes, and all four in one file.
# The smallest file, read first, ends without a newline, and the next
# ends with a comment line without a newline.
S1=CTCGTTGTCAAAAAACTGCTCTCTTGAACATGTTCGGTCATAGAAGCCGTATGTTGCTCG
S2=CGTCAGTCACTGTCCGACACCCTCGATGAAAGGTCGAAGCTATACCCCTCCATTTGACTCGCGATCGTTC
S3=CACGGTAACAATGTCATATTCGTGATACTAGTTGACAATAATTATTTGTCAGTGCAATCGCTCGTGTGTCTTGCCAGTCC
S4=TCTTTCCCGCGCCTGTCCGGACGATTAGAATTGCCTCCGTGTACTAACATAAACAAATTGGGAATGAACAGCATTCATACGCGGTTGGAC
printf '>s1\n%s' $S1 > $AFILE
printf '>s2\n%s\n>s3\n%s\n' $S2 $S3 > $BFILE
printf '>s4\n%s\n;comment' $S4 > $CFILE
printf '>s1\n%s\n>s2\n%s\n>s3\n%s\n>s4\n%s\n' $S1 $S2 $S3 $S4 > $ALLFILE
EXPECT='hit s1 s1
hit s2 s2
hit s3 s3
hit s4 s4'

# check_chunks DESCRIPTION SIDE TOTAL EXONERATE_ARGUMENTS...
# Runs every chunk of SIDE (query or target), then checks that
# each sequence was aligned to itself exactly once.
# With 6 or more chunks, each chunk (under 60 of the 327 bytes) is
# shorter than every record (64 bytes or more), so should hold at most
# one sequence; that needs the start of each file to count as the start
# of a line, so that a chunk can start there.
check_chunks(){
    description=$1
    side=$2
    total=$3
    shift 3
    : > $OUTPUTFILE
    i=1
    while [ $i -le $total ]
    do
        $TIMEOUT $EXONERATE "$@" \
            --${side}chunkid $i --${side}chunktotal $total \
            --showalignment no --showvulgar no \
            --ryo 'hit %qi %ti\n' > $CHUNKFILE
        status=$?
        if [ $status -ne 0 ]
        then
            echo "Problem running exonerate ($description," \
                 "chunk $i of $total): exit status $status"
            clean_exit 1
        fi
        if [ $total -ge 6 ] && [ `grep -c '^hit' $CHUNKFILE` -gt 1 ]
        then
            echo "Unexpected result: $description," \
                 "chunk $i of $total has more than one sequence"
            grep '^hit' $CHUNKFILE
            clean_exit 1
        fi
        cat $CHUNKFILE >> $OUTPUTFILE
        i=$((i + 1))
    done
    if [ "`grep '^hit' $OUTPUTFILE | sort`" = "$EXPECT" ]
    then
        echo "Chunk test OK: $description, $total chunks"
    else
        echo "Unexpected result: $description, $total chunks"
        grep '^hit' $OUTPUTFILE
        clean_exit 1
    fi
    }

# With 10 chunks, chunk 2 is empty and ends at the start of the second
# file read, before the last file.
for total in 1 2 3 4 5 6 10
do
    check_chunks "target chunked" target $total \
        -q $ALLFILE -t $AFILE $BFILE $CFILE
    check_chunks "query chunked" query $total \
        -q $AFILE $BFILE $CFILE -t $ALLFILE
    check_chunks "target chunked, query scanned" target $total \
        -q $ALLFILE -t $AFILE $BFILE $CFILE --forcescan query
done

# A comments-only file without a final newline, read first as the
# smallest: the first chunk must start at the next file's first record.
# (It is listed second, as the alphabet is guessed from the first file.)
printf ';comment' > $NOTEFILE
EXPECT='hit s2 s2
hit s3 s3'
for total in 1 2
do
    check_chunks "target chunked, comments-only file first" target $total \
        -q $ALLFILE -t $BFILE $NOTEFILE
    check_chunks "query chunked, comments-only file first" query $total \
        -q $BFILE $NOTEFILE -t $ALLFILE
    check_chunks "target chunked, query scanned, comments-only file first" \
        target $total -q $ALLFILE -t $BFILE $NOTEFILE --forcescan query
done

clean_exit 0
