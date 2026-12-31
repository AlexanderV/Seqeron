using SuffixTree.Esa;
if (args[0] == "prod") P.Prod(args[1], args[2]);
else if (args[0] == "geno") P.Geno(args[1], args[2]);
else if (args[0] == "e2e") E2E.Run(args[1], args[2], args[3]);
else if (args[0] == "time") Tm.Time(int.Parse(args[1]), int.Parse(args[2]), int.Parse(args[3]), ulong.Parse(args[4]));
else if (args[0] == "mem") Tm.Mem(int.Parse(args[1]), args.Length > 2 ? long.Parse(args[2]) : 10_000_000);
else if (args[0] == "alloc") Tm.Alloc();
else if (args[0] == "limits") Limits.Run();
else if (args[0] == "probe") Probe.Run(args.Skip(1).ToArray());
