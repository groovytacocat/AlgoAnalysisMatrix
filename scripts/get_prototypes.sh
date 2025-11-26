#!/bin/bash

WORK_DIR="/home/tachikoma/workspace/AlgoAnalysisMatrix/"
PROTO_START='^\/\/ BEGIN PROTO$'
PROTO_END='^\/\/ END PROTO$'

SRC_FILE="$1"
HEADER_FILE="$2"

check_dir() {
	if [[ "$(pwd)" != "$WORK_DIR" ]]; then
		cd $WORK_DIR || exit 1
	fi
}

replace_protos() {
	OUTPUT=$(grep -P -A1 "^[a-z].*({|,)$" "$SRC_FILE" | grep -v "int main.*" | grep -Pv "(if .* | for .* | = | ;)" | sed -Ez 's/,\n//g; s/\s\s+/, /g; s/ \{/;/g; s/--\n//g')

	echo -e "$OUTPUT" > /tmp/insert_file.txt

	sed -i.bak -E "/$PROTO_START/,/$PROTO_END/{ 
		/$PROTO_START/{
			p
			r /tmp/insert_file.txt
		}; 
		/$PROTO_END/p; 
		d 
	}" "$HEADER_FILE"

	rm /tmp/insert_file.txt
}

main() {
	if [[ "$#" -ne 2 ]]; then
		echo "Usage: $0 <source file> <header file>"
		exit 1
	else
		check_dir
		replace_protos
	fi
}

main "$@"
