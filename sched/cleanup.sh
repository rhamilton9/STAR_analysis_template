#!/bin/bash
#
# Simple shell script to clean up directories after a run

echo "Only run this cleanup script after all desired data has been gathered!!! Waiting 10 seconds..."

for i in {1..10}; do
	echo "$i"
	sleep 1
done

echo "...Running cleanup."

# Cleanup scheduler/job submission files
rm sched*
rm log/*
rm report/*
rm csh/*
rm out_smallfiles/*

# Cleanup code compilation for submission
rm -r *.package
rm Package*

# Cleanup base data output directories
#datadirbase="/star/u/rjh78/STAR_analysis_template/sched"
#rm $datadirbase/log/*
#rm $datadirbase/output_smallfiles/*

