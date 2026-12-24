cores=$1

tabix --preset vcf pangenome.vcf.gz
locityper target --output database --reference genome.fa --jf-counts counts.jf --variants pangenome.vcf.gz \
    --loci loci.bed --genome GRCh38 --threads "$cores"
# Locityper ends without an error even if it could not add a locus.
missing=$(cut -f 4 loci.bed | while read -r locus; do
    [ -e "database/loci/$locus/success" ] || echo "$locus"
done)
if [ -n "$missing" ]; then
    echo "Locityper could not add these loci:" $missing >&2
    echo "Its messages above give the reasons. Change or remove the loci in the BED file." >&2
    exit 1
fi
# A bundle consists of files, so the directory becomes one.
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner --create --file database.tar database
