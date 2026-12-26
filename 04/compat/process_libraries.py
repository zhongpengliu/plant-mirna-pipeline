"""Use miRador's existing per-library routines with an ordered worker pool."""

from concurrent.futures import ProcessPoolExecutor
import logging
from multiprocessing import get_context
import os
import time

import filterPrecursors
import library
import mapSRNAsToIRs


def process_library(task, genome, bowtie_path, threads, normalize_by, overhang,
                    rpm_threshold, output_folder):
    number, total, filename = task
    name = os.path.splitext(os.path.basename(filename))[0]
    logger = logging.getLogger("miRador")
    logger.info("Beginning to process %s, library %s of %s.", filename, number, total)
    reads = library.Library(filename, genome.chrDict)

    logger.info("Running bowtie on %s", filename)
    start = time.time()
    bowtie_log = reads.mapper(genome.indexFilename, bowtie_path, threads)
    logger.info("Runtime of bowtie for %s: %.2f seconds", reads.mapFilename, time.time() - start)

    logger.info("Creating the mapped list for %s", filename)
    start = time.time()
    reads.createMappedList(genome.chrDict)
    reads.normalizeReads(bowtie_log, normalize_by)
    logger.info("Time to create the mappedList: %.2f seconds", time.time() - start)

    logger.info("Mapping sRNAs to the inverted repeats for %s", filename)
    start = time.time()
    mapped = [mapSRNAsToIRs.mapSRNAsToIRs(genome.IRDictByChr[i], reads.mappedList[i], reads.libDict)
              for i in range(len(genome.chrDict))]
    logger.info("Time to map sRNAs to inverted repeats: %.2f seconds", time.time() - start)
    mapSRNAsToIRs.writeUnfilteredPrecursors(
        os.path.join(output_folder, "libs", name + "_all_precursors.txt"),
        genome.chrDict, genome.IRDictByChr, mapped)

    logger.info("Filtering candidate precursors for %s", filename)
    start = time.time()
    filtered = {}
    for chromosome in sorted(genome.chrDict):
        i = genome.chrDict[chromosome]
        filtered[chromosome] = filterPrecursors.filterPrecursors(
            mapped[i], genome.IRDictByChr[i], reads.libDict, overhang, rpm_threshold)
    logger.info("Time to filter inverted repeats: %.2f seconds", time.time() - start)
    filterPrecursors.writeFilteredPrecursors(
        os.path.join(output_folder, "libs", name + "_candidate_precursors.txt"),
        genome.chrDict, genome.IRDictByChr, filtered)
    return name, filtered


def init_worker(context):
    # The Linux workers inherit the shared reference. Do not send it for each task.
    global worker_context
    worker_context = context


def process_in_worker(task):
    return process_library(task, *worker_context)


def run_libraries(filenames, genome, bowtie_path, threads, normalize_by,
                  overhang, rpm_threshold, output_folder, jobs):
    names = [os.path.splitext(os.path.basename(path))[0] for path in filenames]
    if len(names) != len(set(names)):
        raise ValueError("miRador requires unique library names for its output files.")
    jobs = min(jobs, len(filenames))
    tasks = [(i, len(filenames), path) for i, path in enumerate(filenames, 1)]
    context = (genome, bowtie_path, threads, normalize_by, overhang, rpm_threshold, output_folder)
    os.makedirs("miRadorTempFolder/fastaLibs", exist_ok=True)
    logging.getLogger("miRador").info("Running up to %s libraries with %s Bowtie threads each.",
                                     jobs, threads)
    try:
        if jobs <= 1:
            return [process_library(task, *context) for task in tasks]
        # map returns results in input order, even if libraries finish out of order.
        with ProcessPoolExecutor(max_workers=jobs, mp_context=get_context("fork"),
                                 initializer=init_worker, initargs=(context,)) as pool:
            return list(pool.map(process_in_worker, tasks))
    except SystemExit as error:
        # A few upstream failures call sys.exit() without a nonzero exit code.
        raise RuntimeError("miRador stopped during library processing. Check the preceding log.") from error
