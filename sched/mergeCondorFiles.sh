#!/bin/bash

# Set the input job directory 
jobno="93E60EA99B3AFAD0621B98E8FCBE8647"
datadir="out_smallfiles"

# any modifiers on the filename
modifier="QA"

# Check that relevant directories exists and make them if not
[ ! -d $datadir ] && mkdir $datadir
[ ! -d compiled ] && mkdir compiled
[ ! -d $datadir/temp ] && mkdir $datadir/temp


# Delete previous file if present
#if test -f compiled/${jobno}-*compiled.root; then 
#    rm compiled/${jobno}-*compiled.root
#fi

# Count the files to be merged
total_files=$(ls -1q ${datadir}/${jobno}*${modifier}.root | wc -l)
echo "Merging $total_files files from job $datadir/$jobno*.root"

# Initialize first file if present
longstring="${datadir}/${jobno}_0_${modifier}.root "
if [ $(ls -1q $longstring | wc -l) -eq 0 ]; then
    longstring=""
fi

# Merge 50 file batches, the max allowed by hadd
count_files=1
index_files=1;
count_fifties=0
while [ $count_files -lt $total_files ]; do
    if [ $(( $index_files % 50 )) -eq 0 ]; then 
        # Use root's macro hadd to perform the file merge
	if [ ${#longstring} -ge 0 ]; then
            hadd $datadir/temp/${jobno}_submerge_${count_fifties}.root $longstring
        fi

        # report about the merged files
        batch_lower=$(( 50 * count_fifties))
        batch_upper=$(( 50 * ( count_fifties + 1 ) - 1 )) 
        echo "Merged batch files in range {${batch_lower}..${batch_upper}} to $datadir/temp/${jobno}_submerge_${count_fifties}.root"
        
        count_fifties=$(( count_fifties + 1 ))
        longstring=""
    fi
    
    # Check that the file exists, and add it to the hadd queue
    if test -f ${datadir}/${jobno}_${index_files}_${modifier}.root; then
        echo "Appending file ${datadir}/${jobno}_${index_files}_${modifier}.root"
        longstring="${longstring}${datadir}/${jobno}_${index_files}_${modifier}.root " 
        count_files=$(( count_files + 1 ))
    fi
    index_files=$(( index_files + 1))
done

if [ $(( total_files % 50 )) != 0 ]; then 
    hadd $datadir/temp/${jobno}_submerge_${count_fifties}.root $longstring
    count_fifties=$(( count_fifties + 1 ))
fi 

echo "count at end of merge : $count_files"

# merge the subfiles into the final completed file
longstring=""
for (( i = 0; i < $count_fifties; i++ )); do
    longstring="${longstring}${datadir}/temp/${jobno}_submerge_${i}.root " 
done

hadd -f compiled/${jobno}_${total_files}_${modifier}_compiled.root $longstring
echo "Successfully merged ${count_fifties} subfiles over ${total_files} total files to compiled/${jobno}_${total_files}_${modifier}_compiled.root"

# Clean temp directory
rm -r $datadir/temp
