#!/bin/sh

echo Test: Bgzip compressed
echo Output sequences of all apps are not wrapped to fixed length.


echo -en "\n============================================\n";

for f in dataset_*.f{a,q}.bgz; do

    echo read file once with cat
    cat $f > /dev/null;


    echo -en "\n------------------------------------\n";

    echo == seqkit
    echo data: $f;

    memusg -t -H seqkit seq $f -w 0 -o $f.seqkit.bgz --compress-level 6;

    pigz -cd $f.seqkit.bgz | md5sum;
    /bin/rm $f.seqkit.bgz;


    echo -en "\n------------------------------------\n";

    echo == seqkit_t1
    echo data: $f;

    memusg -t -H seqkit seq $f -w 0 -j 1 -o $f.seqkit.bgz --compress-level 6;

    pigz -cd $f.seqkit.bgz | md5sum;
    /bin/rm $f.seqkit.bgz;


    echo -en "\n------------------------------------\n";

    echo == seqtk+gzip
    echo data: $f;

    memusg -t -H seqtk seq $f | gzip -c > $f.seqtk.bgz;

    pigz -cd $f.seqtk.bgz | md5sum
    /bin/rm $f.seqtk.bgz;


    echo -en "\n------------------------------------\n";

    echo == seqtk+pigz
    echo data: $f;

    memusg -t -H seqtk seq $f | pigz -p 4 -c > $f.seqtk.bgz;

    pigz -cd $f.seqtk.bgz | md5sum
    /bin/rm $f.seqtk.bgz;
done

