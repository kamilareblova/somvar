include { TRIMMING; ALIGN; GATK; COVERAGE1; COMBINECOVERAGEMEAN; COMBINECOVERAGEPROCENTA} from "${params.projectDirectory}/modules"

workflow {
        rawfastq = Channel.fromPath("${params.homeDir}/samplesheet.csv")
    .splitCsv(header: true)
    .map { row ->
        def baseDir = new File("${params.baseDir}")
        def runDir = baseDir.listFiles(new FilenameFilter() {
            public boolean accept(File dir, String name) {
                return name.endsWith(row.run)
            }
        })[0] //get the real folderName that has prepended date

        def fileR1 = file("${runDir}/raw_fastq/${row.name}_R1.fastq.gz", checkIfExists: true)
        def fileR2 = file("${runDir}/raw_fastq/${row.name}_R2.fastq.gz", checkIfExists: true)

                def meta = [name: row.name, run: row.run]
        [
            meta.name,
            meta,
            [ fileR1,  fileR2 ]
                ]
    }
     . view()

processedfastq = TRIMMING(rawfastq)
aligned	= ALIGN(rawfastq)
//varcalling = GATK(aligned)
//normalizovany = NORMALIZACE(varcalling)
//anotovany = ANOTACE(normalizovany)
//anotovany2 = VCF2TXT(anotovany)
//coverage = COVERAGE(aligned)

coverage_results = COVERAGE1(aligned)
coverage_files_collected = coverage_results
    .map { name, sample, f -> tuple(sample.run, file(f)) }
    .groupTuple() // groups by sample.run automatically!
finalcoverage = COMBINECOVERAGEMEAN(coverage_files_collected)
finalprocenta = COMBINECOVERAGEPROCENTA(coverage_files_collected)
}
