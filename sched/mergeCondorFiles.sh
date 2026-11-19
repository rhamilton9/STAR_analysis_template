#!/bin/bash

# Set the input job directory 
jobno="8D40FDC29B0D7B7AD0C0C4530B66DE58"
datadir="out_smallfiles"

# any modifiers on the filename
modifier="EMCalTowerQA_0.20Thresh_P20ic"

# Check that relevant directories exists and make them if not
[ ! -d $datadir ] && mkdir $datadir
[ ! -d compiled ] && mkdir compiled
[ ! -d $datadir/temp ] && mkdir $datadir/temp


# Delete previous file if present
#if test -f compiled/${jobno}-*compiled.root; then 
#    rm compiled/${jobno}-*compiled.root
#fi

# Count the files to be merged
total_files=$(ls -1q ${datadir}/${modifier}*${jobno}* | wc -l)
echo "Merging $total_files files from job ${jobno}"

# Initialize first file if present
longstring="${datadir}/${modifier}_${jobno}_0.root "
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
            hadd $datadir/temp/${modifier}_${jobno}_submerge_${count_fifties}.root $longstring
        fi

        # report about the merged files
        batch_lower=$(( 50 * count_fifties))
        batch_upper=$(( 50 * ( count_fifties + 1 ) - 1 )) 
        echo "Merged batch files in range {${batch_lower}..${batch_upper}} to $datadir/temp/${modifier}_${jobno}_submerge_${count_fifties}.root"
        
        count_fifties=$(( count_fifties + 1 ))
        longstring=""
    fi
    
    # Check that the file exists, and add it to the hadd queue
    if test -f ${datadir}/${modifier}_${jobno}_${index_files}.root; then
        echo "Appending file ${datadir}/${modifier}_${jobno}_${index_files}.root"
        longstring="${longstring}${datadir}/${modifier}_${jobno}_${index_files}.root " 
        count_files=$(( count_files + 1 ))
    fi
    index_files=$(( index_files + 1))
done

if [ $(( total_files % 50 )) != 0 ]; then 
    hadd $datadir/temp/${modifier}_${jobno}_submerge_${count_fifties}.root $longstring
    count_fifties=$(( count_fifties + 1 ))
fi 

echo "count at end of merge : $count_files"

# merge the subfiles into the final completed file
longstring=""
for (( i = 0; i < $count_fifties; i++ )); do
    if test -f ${datadir}/temp/${modifier}_${jobno}_submerge_${i}.root; then
    	longstring="${longstring}${datadir}/temp/${modifier}_${jobno}_submerge_${i}.root " 
    fi
done

hadd -f compiled/${modifier}_${jobno}_${total_files}_compiled.root $longstring
echo "Successfully merged ${count_fifties} subfiles over ${total_files} total files to compiled/${modifier}_${jobno}_${total_files}_compiled.root"

# Clean temp directory
rm -r $datadir/temp
