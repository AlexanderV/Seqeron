using SuffixTree.Esa.Tests.S3.Collections;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, row R9 (the mutants that take no registration with the reader gate in <c>PrepareCounting</c> and <c>KCommon</c>, which no single-threaded test can tell from the original, because a disposed tree refuses the next member that the call reaches
/// itself): a tree that is disposed while a pass runs on another thread. With the registration <c>Dispose</c> waits for the pass (the pass completes), or the pass finds the tree disposed (<see cref="ObjectDisposedException"/>: before it starts, or, for <c>KCommon</c>, at one of the members of the document map that it calls while the disposal is waiting: a registration that is made after the disposal has begun is refused); without it the pass
/// reads a mapping that has been released. Forty attempts for each pass, the disposal 0 to 7 ms after the start of the pass over a container of 2 x 10^6 letters.
/// </summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: builds a container of 2 x 10^6 letters and disposes it while a pass runs, 80 times (work package S3.7); run with --filter Category=Exhaustive")]
public class CollectionConcurrencyExhaustiveTests
{
    [TestCase(false)]
    [TestCase(true)]
    public void ADisposeDuringAPass_WaitsForIt_OrFindsTheTreeDisposed(bool kCommon)
    {
        using var cell = new SampledCell(2_000_000, 200, 0x5337_7001UL);
        int completed = 0, refused = 0;
        for (int attempt = 0; attempt < 40; attempt++)
        {
            EsaSuffixTree tree = CollectionSupport.Open(cell.Target, EsaValidationLevel.Header);
            CollectionIndex index = CollectionIndex.Open(tree);
            using var started = new ManualResetEventSlim();
            Task pass = Task.Run(() =>
            {
                started.Set();
                if (kCommon) _ = index.KCommon();
                else index.PrepareCounting();
            });
            started.Wait();
            var wait = System.Diagnostics.Stopwatch.StartNew();
            while (wait.Elapsed.TotalMilliseconds < attempt % 8) Thread.SpinWait(200);
            tree.Dispose();
            try
            {
                pass.GetAwaiter().GetResult();
                completed++;
            }
            catch (ObjectDisposedException)
            {
                refused++;
            }
        }

        TestContext.Out.WriteLine($"S37-REPORT definition=DisposeDuringAPass kcommon={kCommon} attempts=40 completed={completed} refused={refused}");
        Assert.That(completed + refused, Is.EqualTo(40));
        if (!kCommon) Assert.That(completed, Is.GreaterThan(0), "some of the disposals came while the pass was running, and waited for it");
    }
}
