> all_sequences.fasta

for d in outlet_*; do
    num=$(echo "$d" | sed 's/outlet_//')

    for fasta in "$d"/*.fasta; do

        awk -v outlet="$num" '
        /^>/ {
            sub(/^>/,"")
            print ">" $0 "_outlet_" outlet
            next
        }
        {print}
        ' "$fasta" >> all_sequences.fasta

    done

done