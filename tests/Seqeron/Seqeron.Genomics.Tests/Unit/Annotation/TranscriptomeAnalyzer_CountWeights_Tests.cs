// TRANS-DIFF-001 — count model with observation weights, factors for every gene, size factors of sparse data, and shrunken contrasts.
// Reference values: DESeq2 1.42.0 and apeglm 1.24.0, tools/review/oracles/B19/diff_weights_oracle.R.

using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;
using static Seqeron.Genomics.Tests.Unit.Annotation.TranscriptomeAnalyzer_CountDesigns_Tests;
using static Seqeron.Genomics.Tests.Unit.Annotation.TranscriptomeAnalyzer_CountModel_Tests;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class TranscriptomeAnalyzer_CountWeights_Tests
{
    // Genes of TranscriptomeAnalyzer_CountDesigns_Tests.BatchAndCondition: baseMean, dispersion; log2 fold change, SE, p, padj of c over b;
    // statistic of the likelihood-ratio test for condition.
    private const string Weighted = """
        22.226259 14 0 5.3688688 1 1 4.4056611
        90.160648 0.12254897 0.16124098 0.64743112 0.80332419 0.90642267 0.28881557
        59.11103 0.12919743 0.31852903 0.55096554 0.56317719 0.8828183 0.35646925
        169.46509 0.14462808 -0.64972838 0.65436935 0.32075493 0.79205539 7.6936278
        2.065879 1.0460368 0.6272979 1.5452335 0.68477441 0.90642267 0.23039914
        18.437809 0.25068055 0.0007868799 0.8317072 0.99924512 1 0.49429164
        0.10820443 14 -0.58506026 5.2745453 0.91167863 NaN 0.038945396
        52.263609 0.16488813 0.11518115 0.53102242 0.82828278 0.90642267 0.25513017
        0.89510428 1.9566279 0.69429666 2.592376 0.78883594 0.90642267 2.1006706
        55.197533 0.14987381 0.51535138 0.54731679 0.34639944 0.79205539 1.294389
        39.573799 0.11333404 -0.7445566 0.4971593 0.13423154 0.59887917 5.146694
        37.886258 0.15205104 -0.30567871 0.60433211 0.61298832 0.90539262 0.46232654
        10.909696 0.27731145 -3.6633645 1.0201595 0.00032944654 0.0047769748 21.649433
        14.600482 0.26463963 -0.57468594 0.75555106 0.4468851 0.79606184 1.054388
        102.51978 0.090360238 0.42757571 0.46003993 0.35266539 0.79205539 1.9290006
        32.256653 0.18838996 -0.70025372 0.69099278 0.31086801 0.79205539 1.1502318
        0.41302656 5.607617 0.23137206 3.4256202 0.9461505 NaN 0.020601372
        76.832384 0.083614517 -0.11371792 0.3818925 0.76587514 0.90642267 0.11394447
        1040.4784 0.073135837 -1.8677359 0.42255654 9.8662015e-06 0.00028611984 22.28184
        5.8362014 0.49347127 5.1661949 1.6930096 0.0022771177 0.022012138 13.460522
        4.8261745 0.43324896 1.030137 1.2429424 0.40722381 0.79205539 0.7508492
        20.339841 0.23822429 -0.10600357 0.78627851 0.8927567 0.95888683 0.098281078
        0.50985951 5.8265334 2.9834331 3.7917116 0.43138129 0.79606184 1.495398
        19.031799 0.17845324 -0.530063 0.6429291 0.40968382 0.79205539 1.3202131
        19.527804 0.1809641 0.2272809 0.62606861 0.71658341 0.90642267 0.24317196
        40.672407 0.10758088 0.27754068 0.55109639 0.6145316 0.90539262 0.28109374
        561.7004 0.06268107 0.30849257 0.32193478 0.33793896 0.79205539 0.94536172
        129.59589 0.1389008 -1.8752105 0.50243606 0.00018978677 0.0036692108 13.789214
        60.305981 0.090205653 0.13671978 0.45872996 0.7656728 0.90642267 0.55369269
        208.28138 0.057391614 0.84440462 0.34424895 0.014171387 0.082194047 7.4747633
        21.688684 0.1978084 0.41693898 0.63894569 0.5140515 0.82819409 0.44118211
        20.09704 0.2281751 -0.90752374 0.82624359 0.2720416 0.79205539 1.3785654
        11.435602 0.33100633 -0.74895782 0.8633775 0.38568217 0.79205539 0.89252085
        3.1123264 1.1585394 2.4684448 1.8030494 0.17098712 0.61386134 1.8929471
        16.209791 0.25011013 -0.50378567 0.73745086 0.49451539 0.81948264 0.52967466
        60.146202 0.11506965 1.6187318 0.60455746 0.0074163174 0.054928641 8.1666665
        536.19153 0.1354939 0.45842573 0.53843741 0.39454707 0.79205539 1.3792372
        28.082735 0.1862233 0.45971712 0.65433482 0.48232271 0.81948264 0.5213937
        229.08307 0.065630205 0.590305 0.37974616 0.12007172 0.58034665 15.341547
        2.3901634 1.0700607 -0.48971572 1.5987377 0.75936559 0.90642267 0.6835405
        39.762248 0.11751729 1.5471073 0.50674166 0.0022652873 0.022012138 12.160097
        139.95758 0.10678231 0.66459231 0.49451553 0.1789723 0.61386134 2.2488497
        131.70794 0.12925217 -0.23509327 0.52716713 0.65562914 0.90539262 0.20381845
        1.6871108 2.1328226 -0.64557657 2.2013218 0.76931754 0.90642267 0.24195837
        41.919069 0.12642365 0.2532635 0.52726608 0.63099036 0.90539262 0.36784351
        161.19239 0.066412856 -0.042812302 0.42159701 0.91911552 0.96924909 0.17536592
        12.580303 0.33176111 -0.58939499 0.78529839 0.45293174 0.79606184 0.66178149
        22.401369 0.11956764 -0.64573611 0.48153816 0.17992488 0.61386134 1.790175
        9.2593323 0.38158972 -0.039202247 0.96996127 0.96776123 1 0.12917136
        7.5361795 0.43950158 -0.88366904 0.98925849 0.37171579 0.79205539 0.78857118
        11.232322 0.19984014 0.77295621 0.68854013 0.26160676 0.79205539 1.3097891
        4.7216346 0.53586111 -1.7627892 1.2447334 0.15671748 0.61386134 3.350926
        52.578166 0.097563479 -0.1062522 0.48256719 0.82573008 0.90642267 0.33533279
        372.50115 0.10897818 1.4056231 0.56796574 0.013329668 0.082194047 8.8149365
        41.719783 0.18239858 0.3061939 0.68570684 0.65520895 0.90539262 0.2771122
        17.142249 0.20959959 2.2239768 0.83282909 0.0075763643 0.054928641 10.116611
        133.02512 0.083112384 -0.9557558 0.40570657 0.018483816 0.09746012 6.8566833
        170.22893 0.095791172 3.7304678 0.49023532 2.750623e-14 1.5953614e-12 66.273627
        198.82225 0.078594752 -0.090862433 0.41265614 0.82572379 0.90642267 0.072428043
        1.4555246 1.6135126 2.7664298 2.5275454 0.27373031 0.79205539 1.4152038
        """;

    private const string FactorsPerGene = """
        42.46905 0.32963952 0 1.4966814 1 1 165.99671
        191.5137 0.23769003 0.28118058 0.49712514 0.57165671 0.82890222 1.2354278
        123.28284 0.19528007 0.39622486 0.45404731 0.3828533 0.65152061 3.7889833
        446.88295 0.26289348 -0.95284943 0.5192071 0.066475901 0.23553421 15.272836
        4.1658537 0.9591572 0.89654018 1.1013541 0.41562522 0.65152061 0.92038168
        36.731946 0.29875051 0.4665845 0.57304336 0.41551779 0.65152061 7.2205395
        0.21752578 14 -0.19634316 4.0317215 0.96115871 NaN 0.23234009
        121.2472 0.32138313 0.15494562 0.57862529 0.78886689 0.95767044 1.0276472
        1.2569997 1.9088183 -0.37812104 1.8200691 0.83542345 0.9690912 1.5628922
        114.52487 0.31546029 1.0046279 0.57421558 0.080193264 0.24480049 3.6878613
        71.726156 0.15629101 0.067739528 0.41651241 0.87080577 0.97128335 0.55152666
        88.805482 0.30788244 0.15893426 0.56857714 0.77983826 0.95767044 5.7481567
        20.733714 0.26615294 -2.8847446 0.64960269 8.9632109e-06 0.00010397325 22.214874
        31.794716 0.26901523 0.21033938 0.5490144 0.70162946 0.9248752 3.2647686
        243.07147 0.18367587 1.0023772 0.4368077 0.021745777 0.097019621 11.998856
        66.375151 0.28215509 0.45141586 0.54859788 0.41059113 0.65152061 2.937477
        1.2422856 2.4109739 1.6723949 1.804565 0.35405224 0.64275406 1.657477
        172.26493 0.22079587 0.2202055 0.47983558 0.64629258 0.87174349 0.64539239
        1900.9614 0.22002707 -1.5675119 0.47408035 0.00094494107 0.0060896202 11.827746
        10.743164 0.39790767 4.7272611 0.97457068 1.2308311e-06 1.7847051e-05 28.259542
        11.649173 0.34978574 0.95764521 0.66238178 0.14824447 0.37144549 3.5580284
        46.236558 0.35565282 0.30710583 0.63895251 0.63077272 0.87106709 0.43531475
        0.86216161 4.7528974 3.1889054 2.4419396 0.19158984 NaN 3.3989032
        46.143975 0.29266291 -0.053952937 0.56365468 0.92374308 0.98905344 2.6804946
        41.913521 0.17273832 0.92727854 0.44627074 0.037724231 0.1562861 5.863473
        84.440434 0.17569126 0.72509964 0.43599883 0.096297018 0.26596319 6.9395516
        1354.6585 0.22897289 0.33599705 0.48398547 0.48753823 0.7441373 2.990294
        240.53444 0.20524612 -1.7817077 0.46425485 0.00012415194 0.00090010158 14.064267
        120.66879 0.19554242 0.45325353 0.4548205 0.31898068 0.63796137 1.973149
        434.19577 0.15445492 1.5768467 0.39939885 7.8790293e-05 0.00065283386 22.953981
        42.030929 0.30624687 0.65675446 0.57717626 0.25517267 0.54814869 5.0062173
        43.395181 0.2530332 -0.3551961 0.53013177 0.50284839 0.74782582 0.84090067
        29.767318 0.44386272 0.15216602 0.69362614 0.82635593 0.9690912 2.3431279
        7.22589 0.77142573 1.2820112 0.968303 0.18551059 0.43038456 3.167743
        30.545491 0.27495768 0.043488335 0.5581495 0.9378955 0.98905344 1.1571154
        135.55694 0.28479372 1.5254978 0.54512125 0.0051347567 0.027074171 12.570901
        1241.5712 0.28058686 0.54204725 0.53502573 0.31100107 0.63796137 3.6357231
        57.644778 0.38865321 0.59468247 0.64244188 0.35462293 0.64275406 0.96847025
        519.78993 0.17200271 1.0483892 0.42037832 0.01263416 0.061065106 25.340891
        3.410339 1.0590257 0.21560714 1.1731816 0.85418616 0.97128335 0.089961293
        90.586343 0.25082255 2.0802257 0.51891552 6.1029472e-05 0.00058995156 21.405173
        358.44889 0.23019573 0.69434037 0.48671744 0.15370158 0.37144549 4.0412542
        335.67935 0.32415449 0.1516917 0.57678667 0.79255485 0.95767044 0.53786919
        2.7317879 1.3216536 -0.3785288 1.3336399 0.77653963 0.95767044 0.12921359
        78.670615 0.20220453 0.87583587 0.46676184 0.060599209 0.23431694 5.1043543
        369.24886 0.16658539 0.34323666 0.41485107 0.40802556 0.65152061 3.7164027
        26.68215 0.41699706 0.037001343 0.6777415 0.95646107 0.99062039 0.87961483
        42.355551 0.23117691 -0.26653092 0.50839586 0.60009867 0.84892007 0.6736244
        20.0263 0.36278419 0.79437798 0.64563096 0.21855104 0.48753693 3.3332899
        13.179943 0.41235979 0.076559587 0.70685119 0.91374919 0.98905344 0.19332383
        24.754373 0.31019593 1.0162629 0.59625399 0.088304014 0.25608164 4.7034361
        11.643924 0.56734674 -0.77320271 0.81294454 0.34154665 0.64275406 2.0653871
        117.98718 0.2202988 -0.012565235 0.48203448 0.97920383 0.99638284 0.87123714
        932.22668 0.12621362 2.0326627 0.36070656 1.7482988e-08 5.0700666e-07 45.484192
        89.118281 0.16935098 0.77749546 0.4276218 0.06903589 0.23553421 6.0727324
        43.896838 0.27449698 2.8914086 0.57583829 5.1345326e-07 9.9267631e-06 24.266745
        360.97772 0.27351064 -0.96095138 0.54314857 0.076856533 0.24480049 3.0234009
        367.21594 0.17504534 4.2683679 0.43958824 2.735441e-22 1.5865558e-20 85.413476
        392.92518 0.12774792 0.54660115 0.36387019 0.13304876 0.35076492 6.3128907
        3.0777355 1.1899794 4.2621226 1.4706025 0.0037529287 0.021766986 7.0940559
        """;

    // With the counts of SparseGenes.
    private const string Sparse = """
        38.854285 9.859479 0 3.4639881 1 1 9.6978808
        167.31805 0.78474605 -0.76349829 0.89769702 0.39504284 0.90091887 0.79338797
        107.4832 0.7999484 0.48769071 0.90740158 0.59095093 0.91467668 0.28464376
        377.48383 0.77625483 -1.3253791 0.8902317 0.1365394 0.75833786 5.431581
        3.218268 1.2163772 0.93427456 1.2378486 0.45039497 0.90091887 1.3646678
        28.862438 0.78870698 -0.62641519 0.91470987 0.49345505 0.91467668 0.52255764
        0.17887284 14 -0.58704963 4.0331243 0.88427108 0.98252343 0.064296283
        96.360196 0.78765866 0.21383435 0.90056449 0.81231174 0.97866744 0.21030972
        1.3107162 1.8722027 -0.56296761 1.8190098 0.75694786 0.96865523 2.2086972
        91.877993 0.77303774 0.84346683 0.89340314 0.34511573 0.90091887 0.96238737
        73.257809 0.62269341 -0.54184834 0.806134 0.50148396 0.91467668 0.5047433
        70.410506 0.84841449 -0.70954612 0.93699005 0.44889345 0.90091887 0.60774397
        19.882197 0.72146045 -2.891541 0.96269437 0.00266813 0.04002195 13.790868
        25.842839 0.58339381 0.87887212 0.79744528 0.27041401 0.90091887 1.0970911
        206.18844 0.76347413 0.45377377 0.88383348 0.60766073 0.91467668 1.4646433
        55.340338 0.69790084 -1.3438739 0.85727526 0.11697201 0.75833786 2.3354919
        0.9517278 2.5940881 0.91762978 1.8775596 0.62502907 0.91467668 0.62853256
        144.8976 0.71613625 -0.011886349 0.8573344 0.98893824 1 0.18599589
        1689.4947 1.03792 -1.7349515 1.0281417 0.091514278 0.75833786 2.7242653
        10.06228 1.0379723 4.0954415 1.2620447 0.001174158 0.02348316 12.342216
        9.9375967 0.60897511 0.64122436 0.84969847 0.45045943 0.90091887 0.6197802
        34.464702 0.8887673 -0.2285399 0.97974669 0.8155562 0.97866744 0.13857469
        0.65250058 5.6303373 3.0060967 2.6224305 0.25167033 0.90091887 2.6501599
        35.329972 0.68749226 -0.036033203 0.85220948 0.96627382 1 0.038365389
        41.346585 0.57559928 0.34479175 0.78219175 0.65935629 0.9198468 0.19093271
        69.172063 0.77139503 -0.37556544 0.89440419 0.67455432 0.9198468 0.25107328
        1033.0002 0.86469398 0.46671826 0.9389185 0.61913215 0.91467668 0.27811173
        223.51311 0.79124753 -1.3339309 0.90165918 0.13902861 0.75833786 4.4346346
        102.79344 0.72786086 -0.071171121 0.86577099 0.93448331 1 0.21741623
        340.68571 0.87134154 0.1639666 0.94318575 0.86198855 0.98252343 0.023471621
        34.811183 0.74877841 1.0044639 0.8912504 0.25973076 0.90091887 1.0727573
        40.729838 0.6901504 -0.7158744 0.85401914 0.40189501 0.90091887 0.69090148
        24.384901 0.7387987 -0.054243397 0.88830825 0.95130847 1 0.35277438
        7.1368338 1.1856327 1.1913492 1.1784723 0.31205149 0.90091887 1.0780383
        27.175076 0.72418089 -0.1355081 0.88087351 0.8777408 0.98252343 0.1459671
        103.9656 0.74040667 1.1489371 0.87342787 0.18836394 0.90091887 2.4238195
        1011.5935 1.0758369 0.036278904 1.0467503 0.97235197 1 0.0013969949
        45.310079 0.7580281 0.70594152 0.89198215 0.42869305 0.90091887 0.81890223
        440.00316 0.73860884 0.66271384 0.86803624 0.44518712 0.90091887 4.4329175
        3.4643276 1.3919734 -0.38004634 1.3291128 0.77492418 0.96865523 0.56588541
        68.553287 0.66084707 1.8044898 0.83118507 0.029932357 0.35918828 5.0730678
        294.26906 0.80030809 1.052589 0.90448896 0.24452983 0.90091887 1.2080296
        258.68683 0.81019211 -0.49608513 0.90987661 0.58560055 0.91467668 1.4859592
        3.1616747 1.7939077 -1.2225224 1.5299695 0.42426131 0.90091887 1.4153992
        71.113291 0.71849223 1.0649697 0.8652457 0.21838672 0.90091887 1.5062907
        313.4169 0.74696208 -0.15767618 0.87355027 0.85675974 0.98252343 0.38833467
        23.26241 0.80320285 -0.27383579 0.92565559 0.76736066 0.96865523 0.43447888
        36.760333 0.64812092 -1.0237038 0.83183535 0.21845124 0.90091887 1.6715227
        16.798992 0.74714243 0.56763423 0.9074721 0.5316354 0.91467668 0.38742887
        12.43045 0.73126478 -0.50662215 0.91461888 0.57963625 0.91467668 0.29717265
        19.747532 0.67631992 0.47773367 0.8598164 0.57846868 0.91467668 0.34708557
        10.40337 1.0247256 -0.96945943 1.0686467 0.36430939 0.90091887 1.0409966
        100.1458 0.66720324 -0.28394119 0.82943357 0.73210148 0.96865523 0.54090555
        657.05973 1.0852127 1.1038837 1.0517458 0.29391461 0.90091887 1.1902683
        79.938042 0.77525371 0.57803054 0.89576106 0.51873574 0.91467668 0.64215568
        39.258184 0.46315671 2.9751968 0.73740356 5.4673798e-05 0.0032804279 18.576652
        278.10243 0.53381407 -1.2890403 0.75593046 0.088150299 0.75833786 2.6964715
        297.11422 0.88128046 3.182676 0.95508426 0.00086115565 0.02348316 15.673346
        348.26478 0.89579323 0.42110838 0.95629863 0.65968191 0.9198468 0.26844523
        1.7096972 1.5067311 2.4136078 1.5591798 0.12162269 0.75833786 1.9728871
        """;

    // log2 fold change and SE of c over b with the normal prior, with the Cauchy prior, and of c over the mean of a and b with the normal prior.
    private const string Contrasts = """
        0 0.90972194 -0.012680366 0.71708863 -4.2727757 0.75202993
        0.00096031774 0.2984692 -0.0013491832 0.28751182 -0.13420497 0.25913611
        0.15520233 0.28128284 0.13666199 0.26775267 0.12801487 0.24401321
        -1.1453784 0.29602482 -1.0757721 0.31440204 -0.413731 0.25843275
        0.51280917 0.80649807 0.23348705 0.62131659 0.41144456 0.69942013
        -0.13111397 0.42521568 -0.10163737 0.38910587 0.11191325 0.3707876
        -0.19237891 0.78222585 0.014389521 0.71512361 -0.10093353 0.67222022
        0.10365859 0.3185802 0.089409539 0.29520456 0.053060676 0.27655467
        -0.33334299 0.95800265 -0.071145925 0.67755638 -0.86349973 0.83254041
        0.45951902 0.32253424 0.40379472 0.31321227 0.37666246 0.27983765
        -0.60348345 0.31079478 -0.53037822 0.30523711 -0.70333504 0.27133591
        -0.25255669 0.36432254 -0.2097669 0.33353019 -0.067062065 0.31735406
        -2.8500429 0.50961408 -2.9326133 0.59554711 -3.1272365 0.46093716
        -0.12693546 0.42227841 -0.093303719 0.37725447 0.054188968 0.3685253
        0.49736412 0.2417681 0.46076965 0.23546026 0.58435412 0.20985301
        -0.11502754 0.40444189 -0.089950563 0.35541291 -0.073986733 0.35219879
        0.070380049 0.96638134 0.083566427 0.69841364 0.29891633 0.84117662
        0.043459806 0.24263523 0.040660924 0.23041014 0.0021403396 0.21069914
        -1.8697839 0.22547382 -1.8491398 0.23343802 -1.926712 0.1964031
        3.3672891 0.71384976 3.7831962 0.98581822 1.7023517 0.55536947
        0.41274234 0.52997021 0.27414 0.47038628 0.30297156 0.45574988
        -0.30725546 0.45845454 -0.25887793 0.41341226 -0.50731047 0.39369532
        1.1380116 0.92643138 0.15957865 0.73042252 1.2074502 0.80402509
        -0.46821445 0.34826142 -0.38899507 0.34413918 -0.16175619 0.3057664
        0.26214529 0.35784053 0.22660178 0.33962418 0.088625681 0.30994846
        0.089024045 0.27087504 0.077018583 0.26242773 0.080446234 0.23457786
        0.19060696 0.19207434 0.17102673 0.18812644 0.15832374 0.1665759
        -1.7652782 0.29701849 -1.7262716 0.30465359 -1.8567034 0.25975241
        0.031958032 0.24546993 0.029903728 0.23891487 -0.0069591935 0.21297613
        0.88503097 0.17935172 0.86136761 0.18065162 0.7810617 0.15516468
        0.20079311 0.41373483 0.15709703 0.37510808 0.23885566 0.35940259
        -0.61454829 0.4297819 -0.49436709 0.41991692 -0.62243299 0.37415891
        -0.19340375 0.47125919 -0.12693771 0.42791362 -0.030059801 0.41148286
        0.87878296 0.75858642 0.49543697 0.68472977 0.68784327 0.65746937
        -0.55010205 0.43644229 -0.4338152 0.4118499 -0.43393674 0.38078378
        0.93928674 0.31454653 0.86077412 0.33644582 0.83124728 0.27227195
        0.3134864 0.31596438 0.27272741 0.29432283 0.31663313 0.27488648
        0.28627704 0.39820489 0.22314746 0.36777758 0.18960685 0.34489871
        0.55323747 0.20405812 0.52686491 0.2007079 0.94673553 0.17779221
        -0.24000416 0.84430234 -0.095603198 0.61573601 -0.47068045 0.73409476
        1.5190164 0.29423363 1.4706812 0.30158786 1.2657205 0.25076232
        0.46043431 0.26731556 0.41699793 0.2635073 0.36465435 0.23209425
        -0.23782363 0.2891742 -0.20651969 0.27988959 -0.13491582 0.25171906
        -0.54307841 0.89245784 -0.20577017 0.66425436 -0.79078904 0.77708852
        0.29906379 0.30899139 0.263116 0.29628622 0.15565727 0.26762348
        -0.067354994 0.19363286 -0.064140566 0.18779806 -0.056529659 0.16817771
        -0.35503821 0.49358268 -0.23864658 0.45155963 -0.20877963 0.43106287
        -0.53337489 0.31625535 -0.46740364 0.30889704 -0.46051467 0.27638228
        0.17477142 0.52669265 0.10050397 0.46285181 0.2533412 0.45708678
        -0.60626167 0.56012124 -0.37140268 0.51482568 -0.62242124 0.49084806
        0.66253939 0.40517886 0.54850896 0.39345374 0.49943643 0.34724591
        -1.0036053 0.64633866 -0.65513139 0.64682231 -0.56172459 0.56856289
        -0.38298814 0.26982417 -0.34766854 0.26180383 -0.26217557 0.23493635
        1.43185 0.25528062 1.3846507 0.26040337 1.20286 0.22127777
        0.18521321 0.35096937 0.15558568 0.32622961 0.10514432 0.30462143
        2.5578174 0.41116592 2.5664992 0.43705087 1.2338327 0.33281557
        -1.0317472 0.24989279 -1.0172222 0.25417703 -1.0561041 0.21419456
        3.7585737 0.28356451 3.799317 0.29335714 1.8270029 0.23434605
        -0.094706247 0.21146857 -0.088428688 0.2040215 -0.10871332 0.18378824
        2.0658133 0.912394 1.0612969 1.6853446 1.0548544 0.76920048
        """;

    private static readonly double[] SparseSizeFactors =
    [
        0.908638885623420, 0.531591381137998, 0.716912325331312, 0.937616361752008, 1.180020558369574, 0.928482662632634, 1.178578657671593,
        1.036312820883799, 0.547250778707915, 0.672831998744506, 1.526067467839560, 1.799738014933095, 1.235583840752106, 1.841952557634109,
    ];

    private static List<(string GeneId, IReadOnlyList<double> Counts)> Genes => Parse(BatchAndCondition).Genes;

    private static List<(string GeneId, IReadOnlyList<double> Counts)> SparseGenes => Genes
        .Select((g, i) => (g.GeneId, (IReadOnlyList<double>)g.Counts.Select((c, j) => j == 5 * i % 14 ? 0 : c).ToArray())).ToList();

    private static CountModelVariable Batch => CountModelVariable.Factor("batch", Batches);

    private static CountModelDesign CreateDesign(string reference = "a") => CountModelDesign.Create(Batch, Condition(Unbalanced, reference));

    private static double[][] Matrix(int genes, Func<int, int, double> value) =>
        Enumerable.Range(0, genes).Select(i => Enumerable.Range(0, 14).Select(j => value(i, j)).ToArray()).ToArray();

    // From 0 to 1.
    private static double[][] Weights(int genes) => Matrix(genes, (i, j) => (3 * i + 5 * j) % 17 == 0 ? 0 : ((7 * i + 3 * j) % 10 + 1) / 10.0);

    private static void AssertEqual(CountModel actual, CountModel expected)
    {
        Assert.That(actual.WaldTest(actual.Design.Contrast("condition", "c", "b")),
            Is.EqualTo(expected.WaldTest(expected.Design.Contrast("condition", "c", "b"))));
        Assert.That(actual.ShrinkFoldChanges("condition_c_vs_a").Genes, Is.EqualTo(expected.ShrinkFoldChanges("condition_c_vs_a").Genes));
    }

    // Where the reference gives an estimate at the upper bound of the dispersion that is the second maximum of the likelihood, only the base
    // mean is compared (gene 0: b and c have no reads).
    private static void AssertMatches(CountModel model, string expectedValues, params int[] secondMaximum)
    {
        var wald = model.WaldTest(model.Design.Contrast("condition", "c", "b"), alpha: 0.1);
        var ratio = model.LikelihoodRatioTest(CountModelDesign.Create(Batch));
        double[][] expected = Table(expectedValues);
        Assert.That(wald, Has.Count.EqualTo(expected.Length));
        for (int i = 0; i < wald.Count; i++)
        {
            var (r, e) = (wald[i], expected[i]);
            Assert.That(r.BaseMean, Is.EqualTo(e[0]).Within(1e-5).Percent, $"g{i} base mean");
            if (secondMaximum.Contains(i)) continue;
            Assert.Multiple(() =>
            {
                Assert.That(r.Dispersion, Is.EqualTo(e[1]).Within(1e-2 * e[1]), $"g{i} dispersion");
                Assert.That(r.Log2FoldChange, Is.EqualTo(e[2]).Within(1e-3), $"g{i} fold change");
                Assert.That(r.StandardError, Is.EqualTo(e[3]).Within(5e-3 * e[3]), $"g{i} standard error");
                Assert.That(r.PValue, Is.EqualTo(e[4]).Within(2e-3), $"g{i} p");
                Assert.That(r.AdjustedPValue, Is.EqualTo(e[5]).Within(5e-3), $"g{i} adjusted");
                Assert.That(ratio[i].Statistic, Is.EqualTo(e[6]).Within(Math.Max(0.05, 0.01 * e[6])), $"g{i} likelihood ratio");
            });
        }
    }

    [Test]
    public void ObservationWeights_MatchDESeq2() =>
        AssertMatches(FitCountModel(Genes, CreateDesign(), observationWeights: Weights(60)), Weighted, 0);

    [Test]
    public void FactorsPerGene_MatchDESeq2() => AssertMatches(
        FitCountModel(Genes, CreateDesign(), normalization: CountNormalization.FromGeneFactors(
            Matrix(60, (i, j) => Math.Exp(0.3 * Math.Sin(1.3 * i + 2.1 * j))))),
        FactorsPerGene);

    [Test]
    public void PositiveCounts_MatchDESeq2()
    {
        var samples = Enumerable.Range(0, 14).Select(j => (IReadOnlyList<double>)SparseGenes.Select(g => g.Counts[j]).ToArray()).ToList();
        Assert.That(CalculateSizeFactors(samples, SizeFactorMethod.PositiveCounts), Is.EqualTo(SparseSizeFactors).Within(1e-12));
        Assert.Throws<ArgumentException>(() => CalculateSizeFactors(samples), "every gene has a zero");
        Assert.Throws<ArgumentException>(() => FitCountModel(SparseGenes, CreateDesign()));

        CountModel model = FitCountModel(SparseGenes, CreateDesign(), normalization: CountNormalization.PositiveCounts);
        AssertMatches(model, Sparse);
        AssertEqual(FitCountModel(SparseGenes, CreateDesign(), normalization: CountNormalization.FromSizeFactors(
            CalculateSizeFactors(samples, SizeFactorMethod.PositiveCounts))), model);
    }

    [Test]
    public void PositiveCounts_AreMediansOverTheGenesOfTheSample()
    {
        // Geometric means √(4·9) = 6, √8, √1; medians of the ratios of sample 1: 4/6 and 8/√8, of sample 2: 9/6 and 1.
        double[] factors = CalculateSizeFactors([[4, 8, 0], [9, 0, 1]], SizeFactorMethod.PositiveCounts).ToArray();
        double first = Math.Sqrt(4.0 / 6 * Math.Sqrt(8)), second = Math.Sqrt(1.5);
        double centre = Math.Sqrt(first * second);
        Assert.That(factors, Is.EqualTo(new[] { first / centre, second / centre }).Within(1e-14));
        Assert.Throws<ArgumentException>(() => CalculateSizeFactors([[4, 8], [0, 0]], SizeFactorMethod.PositiveCounts), "sample without reads");
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateSizeFactors([[1]], (SizeFactorMethod)5));
    }

    [Test]
    public void ShrunkenContrasts_MatchDESeq2AndApeglm()
    {
        CountModelDesign design = CreateDesign();
        CountModel model = FitCountModel(Genes, design);
        CountModelContrast levels = design.Contrast("condition", "c", "b"), mean = design.Contrast([0, 0, -0.5, 1]);
        var normal = model.ShrinkFoldChanges(levels, FoldChangePrior.Normal);
        var cauchy = model.ShrinkFoldChanges(levels);
        var overMean = model.ShrinkFoldChanges(mean, FoldChangePrior.Normal);
        // DESeq2 gives the deviation of one level; the difference of two has twice its variance, c − (a + b)/2 one and a half times.
        Assert.That(normal.PriorScale, Is.EqualTo(Math.Sqrt(2) * 1.386401189).Within(1e-4));
        Assert.That(overMean.PriorScale, Is.EqualTo(Math.Sqrt(1.5) * 1.386401189).Within(1e-4));
        Assert.That(cauchy.PriorScale, Is.EqualTo(0.7044242602 / Math.Log(2)).Within(1e-4));
        double[][] expected = Table(Contrasts);
        for (int i = 0; i < expected.Length; i++)
        {
            double[] e = expected[i];
            Assert.Multiple(() =>
            {
                Assert.That(normal.Genes[i].Log2FoldChange, Is.EqualTo(e[0]).Within(3e-4), $"g{i} normal");
                Assert.That(normal.Genes[i].PosteriorDeviation, Is.EqualTo(e[1]).Within(3e-4), $"g{i} normal, deviation");
                Assert.That(cauchy.Genes[i].Log2FoldChange, Is.EqualTo(e[2]).Within(1e-2), $"g{i} Cauchy");
                Assert.That(cauchy.Genes[i].PosteriorDeviation, Is.EqualTo(e[3]).Within(5e-3), $"g{i} Cauchy, deviation");
                Assert.That(overMean.Genes[i].Log2FoldChange, Is.EqualTo(e[4]).Within(3e-4), $"g{i} over the mean");
                Assert.That(overMean.Genes[i].PosteriorDeviation, Is.EqualTo(e[5]).Within(3e-4), $"g{i} over the mean, deviation");
            });
        }
    }

    [TestCase(FoldChangePrior.Normal)]
    [TestCase(FoldChangePrior.Cauchy)]
    public void ShrunkenContrasts_DoNotDependOnTheReferenceLevel(FoldChangePrior prior)
    {
        FoldChangeShrinkage Shrink(string reference, string numerator, string denominator)
        {
            CountModelDesign design = CreateDesign(reference);
            return FitCountModel(Genes, design).ShrinkFoldChanges(design.Contrast("condition", numerator, denominator), prior);
        }

        var expected = Shrink("a", "c", "b");
        foreach (var (other, sign) in new[] { (Shrink("b", "c", "b"), 1), (Shrink("c", "c", "b"), 1), (Shrink("a", "b", "c"), -1) })
        {
            Assert.That(other.PriorScale, Is.EqualTo(expected.PriorScale).Within(1e-5));
            // Gene 0 has no reads in b and c: there the small ridge on the coefficients matters. The N(0, 15²) prior of the other coefficients
            // of the Cauchy model refers to other quantities for every reference; the mode moves by less than 1 % of its deviation (gene 6:
            // 0.01439 and 0.00954, deviation 0.715; the same values by direct maximisation with scipy, and equal ones with a prior sd of 10⁴).
            for (int i = 1; i < expected.Genes.Count; i++)
                Assert.That(sign * other.Genes[i].Log2FoldChange, Is.EqualTo(expected.Genes[i].Log2FoldChange)
                    .Within(prior == FoldChangePrior.Cauchy ? 0.01 * expected.Genes[i].PosteriorDeviation : 2e-3), $"g{i}");
        }
    }

    [Test]
    public void ShrunkenContrasts_OfWeights_AreThoseOfTheSameComparison()
    {
        CountModelDesign design = CreateDesign();
        CountModel model = FitCountModel(Genes, design);
        // For the Cauchy prior the other coefficients differ in their meaning, and their wide prior matters little (see above).
        var cauchy = model.ShrinkFoldChanges(design.Contrast([0, 0, -1, 1])).Genes;
        var normal = model.ShrinkFoldChanges(design.Contrast([0, 0, -1, 1]), FoldChangePrior.Normal).Genes;
        var expectedCauchy = model.ShrinkFoldChanges(design.Contrast("condition", "c", "b")).Genes;
        var expectedNormal = model.ShrinkFoldChanges(design.Contrast("condition", "c", "b"), FoldChangePrior.Normal).Genes;
        var coefficient = model.ShrinkFoldChanges(design.Contrast([0, 0, 0, 1])).Genes;
        var expectedCoefficient = model.ShrinkFoldChanges("condition_c_vs_a").Genes;
        // An interaction-free matrix design gives the same Cauchy shrinkage as the variables.
        var rows = new double[14, 4];
        for (int j = 0; j < 14; j++)
            (rows[j, 0], rows[j, 1], rows[j, 2], rows[j, 3]) = (1, Batches[j] == "y" ? 1 : 0, Unbalanced[j] == "b" ? 1 : 0, Unbalanced[j] == "c" ? 1 : 0);
        var matrix = CountModelDesign.FromMatrix(["i", "y", "b", "c"], rows);
        var fromMatrix = FitCountModel(Genes, matrix).ShrinkFoldChanges(matrix.Contrast([0, 0, -1, 1])).Genes;
        for (int i = 1; i < 60; i++)
        {
            Assert.That(cauchy[i].Log2FoldChange, Is.EqualTo(expectedCauchy[i].Log2FoldChange)
                .Within(0.01 * expectedCauchy[i].PosteriorDeviation), $"g{i} Cauchy");
            Assert.That(normal[i].Log2FoldChange, Is.EqualTo(expectedNormal[i].Log2FoldChange).Within(1e-9), $"g{i} normal");
            Assert.That(coefficient[i].Log2FoldChange, Is.EqualTo(expectedCoefficient[i].Log2FoldChange).Within(1e-6), $"g{i} coefficient");
            Assert.That(fromMatrix[i].Log2FoldChange, Is.EqualTo(cauchy[i].Log2FoldChange).Within(1e-6), $"g{i} matrix");
        }

        Assert.Throws<ArgumentException>(() => FitCountModel(Genes, matrix).ShrinkFoldChanges(matrix.Contrast([0, 0, -1, 1]), FoldChangePrior.Normal));
        Assert.Throws<ArgumentException>(() => model.ShrinkFoldChanges(matrix.Contrast("c")), "contrast of another design");
    }

    [Test]
    public void ObservationWeights_OnlyTheirRatiosWithinAGeneMatter()
    {
        CountModelDesign design = CreateDesign();
        CountModel plain = FitCountModel(Genes, design), weighted = FitCountModel(Genes, design, observationWeights: Weights(60));
        AssertEqual(FitCountModel(Genes, design, observationWeights: Matrix(60, (i, _) => i + 1)), plain);
        double[][] weights = Weights(60);
        AssertEqual(FitCountModel(Genes, design, observationWeights: Matrix(60, (i, j) => 8 * weights[i][j])), weighted);
        Assert.That(weighted.WaldTest(design.Contrast("condition", "c", "b")), Is.Not.EqualTo(plain.WaldTest(design.Contrast("condition", "c", "b"))));
    }

    [Test]
    public void ObservationWeights_AnOutlierWithoutWeight_IsNone()
    {
        var genes = Genes;
        double[] counts = genes[2].Counts.ToArray();
        counts[2] = 50 * counts[2] + 1000;
        genes[2] = (genes[2].GeneId, counts);
        CountModelDesign design = CreateDesign();
        CountModelContrast contrast = design.Contrast("condition", "c", "b");
        Assert.That(FitCountModel(genes, design).WaldTest(contrast)[2].PValue, Is.NaN);
        var result = FitCountModel(genes, design, observationWeights: Matrix(60, (i, j) => (i, j) == (2, 2) ? 1e-4 : 1)).WaldTest(contrast)[2];
        var original = FitCountModel(Genes, design).WaldTest(contrast)[2];
        Assert.That(result.Log2FoldChange, Is.EqualTo(original.Log2FoldChange).Within(0.2));
        Assert.That(result.PValue, Is.InRange(0, 1));
    }

    [Test]
    public void ObservationWeights_ThatLeaveALevelWithoutCounts_GiveNoResult()
    {
        CountModelDesign design = CreateDesign();
        double[][] weights = Matrix(60, (i, j) => i == 3 && Unbalanced[j] == "b" || i == 4 ? 0 : i == 5 && Unbalanced[j] == "a" ? 0.005 : 1);
        CountModel model = FitCountModel(Genes, design, observationWeights: weights);
        var wald = model.WaldTest(design.Contrast("condition", "c", "b"));
        var ratio = model.LikelihoodRatioTest(CountModelDesign.Create(Batch));
        foreach (int i in new[] { 3, 4 })
        {
            Assert.That(wald[i].Log2FoldChange, Is.NaN, $"g{i}");
            Assert.That(wald[i].PValue, Is.NaN, $"g{i}");
            Assert.That(ratio[i].PValue, Is.NaN, $"g{i}");
            Assert.That(model.ShrinkFoldChanges("condition_c_vs_a").Genes[i].Log2FoldChange, Is.NaN, $"g{i}");
        }

        Assert.That(wald[3].BaseMean, Is.GreaterThan(0));
        Assert.That(wald[4].BaseMean, Is.Zero);
        // Small weights still determine the coefficients, although the Cox-Reid adjustment leaves the samples out.
        Assert.That(wald[5].PValue, Is.InRange(0, 1));
        Assert.That(wald[5].Dispersion, Is.InRange(1e-8, 14));
    }

    [Test]
    public void FactorsPerGene_EqualInAllGenes_AreSizeFactors()
    {
        CountModelDesign design = CreateDesign();
        var samples = Enumerable.Range(0, 14).Select(j => (IReadOnlyList<double>)Genes.Select(g => g.Counts[j]).ToArray()).ToList();
        var factors = CalculateSizeFactors(samples);
        CountModel expected = FitCountModel(Genes, design);
        AssertEqual(FitCountModel(Genes, design, normalization: CountNormalization.FromSizeFactors(factors)), expected);
        AssertEqual(FitCountModel(Genes, design, normalization: CountNormalization.FromGeneFactors(Matrix(60, (_, j) => factors[j]))), expected);
    }

    [Test]
    public void TwoGroups_UseTheGivenNormalization()
    {
        var genes = SparseGenes.Select(g => (g.GeneId, (IReadOnlyList<double>)g.Counts.Take(6).ToArray(), (IReadOnlyList<double>)g.Counts.Skip(6).ToArray())).ToList();
        var design = CountModelDesign.Create(Batch);
        Assert.That(FindDifferentiallyExpressedFromCounts(genes, normalization: CountNormalization.PositiveCounts), Is.EqualTo(
            FitCountModel(SparseGenes, design, normalization: CountNormalization.PositiveCounts)
                .WaldTest(design.Contrast("batch_y_vs_x"), log2FoldChangeThreshold: 1)));
        Assert.Throws<ArgumentException>(() => FindDifferentiallyExpressedFromCounts(genes));
    }

    [Test]
    public void InvalidFactorsAndWeights_Throw()
    {
        CountModelDesign design = CreateDesign();
        Assert.Multiple(() =>
        {
            foreach (double invalid in new[] { 0, -1, double.NaN, double.PositiveInfinity })
            {
                Assert.Throws<ArgumentException>(() => CountNormalization.FromSizeFactors([1, invalid]), $"{invalid}");
                Assert.Throws<ArgumentException>(() => CountNormalization.FromGeneFactors([[1, 1], [1, invalid]]), $"{invalid}");
            }

            foreach (double invalid in new[] { -1, double.NaN, double.PositiveInfinity })
            {
                Assert.Throws<ArgumentException>(
                    () => FitCountModel(Genes, design, observationWeights: Matrix(60, (i, j) => (i, j) == (7, 7) ? invalid : 1)), $"{invalid}");
            }

            Assert.Throws<ArgumentNullException>(() => CountNormalization.FromSizeFactors(null!));
            Assert.Throws<ArgumentNullException>(() => CountNormalization.FromGeneFactors(null!));
            Assert.Throws<ArgumentException>(() => FitCountModel(Genes, design, normalization: CountNormalization.FromSizeFactors([1, 2])), "samples");
            Assert.Throws<ArgumentException>(
                () => FitCountModel(Genes, design, normalization: CountNormalization.FromGeneFactors(Matrix(59, (_, _) => 1))), "genes");
            Assert.Throws<ArgumentException>(() => FitCountModel(Genes, design, observationWeights: Matrix(59, (_, _) => 1)), "genes");
            Assert.Throws<ArgumentException>(() => FitCountModel(Genes, design, observationWeights: [.. Matrix(59, (_, _) => 1), [1.0]]), "samples");
        });
    }
}
