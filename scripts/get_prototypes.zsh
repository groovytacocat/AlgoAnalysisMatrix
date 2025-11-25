#!/bin/zsh

if [[ "$#" -ne 1 ]]; then
	echo "Usage: $0 <source file>"
	exit 1
fi

SRC="$1"

grep -E "^[a-z].*{$" "$1" | grep -v "int main.*" | grep -Eo "^[a-z][^)]*)" | sed -e "s/)/);/g"
