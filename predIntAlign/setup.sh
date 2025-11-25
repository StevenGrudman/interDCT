#!/bin/bash

for file in `cat ../pdbs.txt`; do
	mkdir alignedTo.$file
done
mkdir interfaceResMappedCounts
