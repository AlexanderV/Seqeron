using System.Globalization;
using System.Xml.Linq;

namespace Seqeron.Genomics.Tests.Architecture;

/// <summary>
/// Guard of the test run settings (B09 WP115b, F561). NUnit3TestAdapter replaces the filter of a <c>dotnet test --filter</c> run by an empty one, and so runs the WHOLE assembly,
/// when the filter selects more tests than <c>NUnit.AssemblySelectLimit</c> (default 2000). This assembly holds tens of thousands of tests: every settings file of the
/// repository has to set the limit out of reach, and the default settings file has to be the one every project uses.
/// </summary>
[TestFixture]
[Category("Architecture")]
public class TestRunSettingsTests
{
    private static string RepoRoot()
    {
        string? dir = AppContext.BaseDirectory;
        while (dir != null && !File.Exists(Path.Combine(dir, "Seqeron.sln")))
            dir = Path.GetDirectoryName(dir);
        return dir ?? throw new DirectoryNotFoundException("Seqeron.sln not found above " + AppContext.BaseDirectory);
    }

    [TestCase("Tests.runsettings")]
    [TestCase("CodeCoverage.runsettings")]
    public void SettingsFile_KeepsTheAdapterFromDroppingTheTestFilter(string file)
    {
        var settings = XDocument.Load(Path.Combine(RepoRoot(), file));

        var limit = settings.Root!.Element("NUnit")?.Element("AssemblySelectLimit")?.Value;

        Assert.That(limit, Is.EqualTo(int.MaxValue.ToString(CultureInfo.InvariantCulture)));
    }

    [Test]
    public void DirectoryBuildProps_MakesTheSettingsFileTheDefaultOfEveryProject()
    {
        var props = XDocument.Load(Path.Combine(RepoRoot(), "Directory.Build.props"));

        var paths = props.Descendants("RunSettingsFilePath").Select(e => e.Value.Trim()).ToArray();

        Assert.That(paths, Is.EqualTo(new[] { "$(MSBuildThisFileDirectory)Tests.runsettings" }));
    }
}
