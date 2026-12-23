// Command-line front end of the Seqeron.Genomics.IO binary writers, used by writers_crosscheck.py.
// Reads one command per line from the file given as argument (tab-separated).
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/Seqeron.Genomics.IO.csproj
#:property TreatWarningsAsErrors=false
#:property PublishAot=false

using Seqeron.Genomics.IO;

foreach (var command in File.ReadLines(args[0]))
{
    var f = command.Split('\t');
    switch (f[0])
    {
        case "bgzf": // source destination
            BgzfWriter.CompressFile(f[1], f[2]);
            break;
        case "tabix": // file preset csi(0/1) minShift indexPath
            var config = f[2] switch
            {
                "vcf" => TabixConfig.Vcf,
                "bed" => TabixConfig.Bed,
                "gff" => TabixConfig.Gff,
                "sam" => TabixConfig.Sam,
                _ => Generic(f[2])
            };
            TabixIndexWriter.Build(f[1], config, f[3] == "1", int.Parse(f[4]), f[5]);
            break;
        case "bcfidx": // file minShift indexPath
            TabixIndexWriter.BuildBcf(f[1], int.Parse(f[2]), f[3]);
            break;
        case "bcf": // source.vcf destination mode(records|lines) compressed(0/1)
            var (header, records) = VcfParser.ParseFileWithHeader(f[1]);
            using (var writer = BcfWriter.Create(f[2], header, compressed: f[4] == "1"))
            {
                if (f[3] == "lines")
                    foreach (var line in File.ReadLines(f[1]))
                    {
                        if (line.Length > 0 && line[0] != '#')
                            writer.WriteVcfLine(line);
                    }
                else
                    foreach (var record in records)
                        writer.Write(record);
            }
            break;
        case "bigbed": // bed chrom.sizes destination compress(0/1) blockSize itemsPerSlot bedN(-) as(-) extraIndex(-)
            BigBedWriter.Write(f[3], BigBedWriter.ReadBedItems(f[1]), BigBedWriter.ReadChromosomeSizes(f[2]),
                new BigBedWriteOptions
                {
                    Compress = f[4] == "1",
                    BlockSize = int.Parse(f[5]),
                    ItemsPerSlot = int.Parse(f[6]),
                    DefinedFieldCount = f[7] == "-" ? null : int.Parse(f[7]),
                    AutoSql = f[8] == "-" ? null : File.ReadAllText(f[8]),
                    ExtraIndexFields = f[9] == "-" ? [] : f[9].Split(',')
                });
            break;
        case "bedToBigBed": // bed sizes destination compress(0/1) bedN(-) sizesKind(text|2bit|alias) flags(tab,sort,overlap,fix or -)
            var flags = f[7].Split(',');
            try
            {
                BigBedWriter.Write(f[3],
                    BigBedWriter.ReadBedItems(f[1], new BigBedInputOptions { TabSeparated = flags.Contains("tab"), Sort = flags.Contains("sort") }),
                    f[6] switch
                    {
                        "2bit" => BigBedWriter.ReadTwoBitSizes(f[2]),
                        "alias" => BigBedChromosomeAliases.Open(f[2]),
                        _ => BigBedWriter.ReadChromosomeSizes(f[2])
                    },
                    new BigBedWriteOptions
                    { FixScores = flags.Contains("fix"),
                        Compress = f[4] == "1",
                        DefinedFieldCount = f[5] == "-" ? null : int.Parse(f[5]),
                        AllowOneBaseOverlap = flags.Contains("overlap")
                    });
            }
            catch (Exception e) when (e is InvalidDataException or ArgumentException)
            {
                File.WriteAllText(f[3] + ".error", e.Message);
            }
            break;
        case "bigbed-dump": // bigbed destination: our reader's items and zoom records
            using (var reader = BigBedReader.Open(f[1]))
                File.WriteAllLines(f[2], reader.ReadItems()
                    .Select(i => $"{i.Chrom}\t{i.Start}\t{i.End}" + (i.Rest.Length == 0 ? "" : "\t" + i.Rest))
                    .Concat(reader.ZoomLevels.SelectMany((z, level) => reader.Chromosomes.SelectMany(c => reader.ReadZoomRecords(level, c.Name, 0, c.Size))
                        .Select(r => $"#{z.ReductionLevel}\t{r}"))));
            break;
        default:
            throw new InvalidOperationException("Unknown command " + f[0]);
    }
}

// "g:seq,begin,end,zeroBased,meta,skip"
static TabixConfig Generic(string text)
{
    var p = text[2..].Split(',');
    return new TabixConfig(p[3] == "1" ? 0x10000 : 0, int.Parse(p[0]), int.Parse(p[1]), int.Parse(p[2]), p[4][0], int.Parse(p[5]));
}
