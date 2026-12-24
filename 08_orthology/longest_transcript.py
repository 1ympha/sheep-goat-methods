import sys

def parse_gff3(input_file, output_file):
    genes = {}  # 存储基因和其转录本信息
    transcripts = {}  # 存储转录本的长度和CDS信息

    with open(input_file, 'r') as file:
        for line in file:
            if line.startswith('#') or line.strip() == '':
                continue  # 跳过注释和空行

            parts = line.strip().split('\t')
            feature_type = parts[2]
            start, end = int(parts[3]), int(parts[4])
            attributes = parts[8]

            # 解析属性字段
            attr_dict = {attr.split('=')[0]: attr.split('=')[1] for attr in attributes.split(';') if '=' in attr}

            if feature_type == 'mRNA':
                transcript_id = attr_dict['ID'].replace('transcript:', '')
                gene_id = attr_dict.get('Parent').replace('gene:', '')
                transcript_length = end - start + 1  # 计算转录本的长度

                # 更新基因和转录本信息
                genes.setdefault(gene_id, []).append(transcript_id)
                transcripts[transcript_id] = {'length': transcript_length, 'cds': set()}

            elif feature_type == 'CDS':
                transcript_id = attr_dict['Parent'].replace('transcript:', '')
                if transcript_id in transcripts:
                    cds_id = attr_dict['ID'].replace('CDS:', '')
                    transcripts[transcript_id]['cds'].add(cds_id)

    # 确定每个基因的最长转录本并写入输出文件
    with open(output_file, 'w') as out:
        for gene_id, transcript_ids in genes.items():
            # 选择长度最长的转录本
            longest_transcript = max(transcript_ids, key=lambda t: transcripts[t]['length'])
            cds_ids = transcripts[longest_transcript]['cds']
            cds_id = sorted(cds_ids)[0] if cds_ids else 'N/A'  # 如果有CDS，选择第一个；否则写入'N/A'
            out.write(f"{gene_id}\t{longest_transcript}\t{cds_id}\n")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python longest_transcript.py input.gff output.info")
        sys.exit(1)

    input_file, output_file = sys.argv[1], sys.argv[2]
    parse_gff3(input_file, output_file)
