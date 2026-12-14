#!/bin/bash
# unpacks the 6 genomes (+ UCD10X) from the project files into <genomes_dir>, checks zip CRCs
set -e
PF=${PF:-/mnt/project-files}; GD=$1; S=$(cd $(dirname $0)/..; pwd)/scripts/utils; mkdir -p $GD
python3 -I $S/unzip_split_member.py Capsicum_annuum $GD/Ca.fa "$PF/새 압축.z01" "$PF/새 압축.z02" $PF/uploads/hearth/c3f8ae7d-fb48-4c0d-83c7-87b2970f71bb
python3 -I $S/unzip_split_member.py Nicotiana_attenuata $GD/Na.fa "$PF/새 압축 (1).z01" "$PF/새 압축 (1).zip"
python3 -I $S/unzip_split_member.py GCA_002878395.3_UCD10Xv1.1_genomic.fna $GD/Ca_alt.fa "$PF/새 압축 (2).z01" "$PF/새 압축 (2).z02" "$PF/새 압축 (2).z03" "$PF/새 압축 (2).z04" "$PF/새 압축 (2).z05" $PF/uploads/hearth/b3c334bd-903b-4c89-b232-864a89b54422
zcat $PF/GCF_001406875.1_SPENNV200_genomic.fna.gz > $GD/Sp.fa
zcat $PF/Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.toplevel.fa.gz > $GD/Sl.fa
zcat $PF/Solanum_tuberosum.SolTub_3.0.dna.toplevel.fa.gz > $GD/St.fa
unzip -p $PF/01.SME-HQ-reference_fasta.zip > $GD/Sm.fa
# expected CRC32 (zip central directory): Ca 0x2e93b2a3, Na 0xdb85e993, UCD10X 0x6ec91990 -> compare with the lines printed above
python3 -I $S/zip_cd_crc.py $PF/uploads/hearth/c3f8ae7d-fb48-4c0d-83c7-87b2970f71bb; python3 -I $S/zip_cd_crc.py "$PF/새 압축 (1).zip" | tail -1
python3 -I $S/zip_cd_crc.py $PF/uploads/hearth/b3c334bd-903b-4c89-b232-864a89b54422 | grep GCA_.*fna
for f in $GD/*.fa; do samtools faidx $f 2>/dev/null || echo "samtools not found" >&2; done
