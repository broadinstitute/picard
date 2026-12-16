package picard.cmdline;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/**
 * The command line programs that {@link PicardCommandLine} finds in its default packages, written to a resource at build time
 * (gradle task {@code generateCommandLineProgramIndex}).
 *
 * Finding the programs by scanning the packages loads every class in them, about a thousand, which is a large part of the
 * time it takes to start a program. {@link PicardCommandLine} looks the requested program up here first and only scans when the index
 * is missing, was written for other packages, or does not hold the name.
 */
public final class CommandLineProgramIndex {

    /** Name of the index resource, in the package of {@link PicardCommandLine}. */
    static final String RESOURCE_NAME = "command-line-programs.tsv";

    private static final String PACKAGES_KEY = "#packages";

    private CommandLineProgramIndex() {}

    /**
     * Writes the index of the programs in the default packages of {@link PicardCommandLine}.
     * @param args a single argument: the resource root directory to write the index under
     */
    public static void main(final String[] args) throws IOException {
        if (args.length != 1) {
            throw new IllegalArgumentException("usage: CommandLineProgramIndex <resource root directory>");
        }
        final List<String> packages = PicardCommandLine.getPackageList();
        final Path index = Paths.get(args[0]).resolve(PicardCommandLine.class.getPackageName().replace('.', '/')).resolve(RESOURCE_NAME);
        Files.createDirectories(index.getParent());
        write(packages, PicardCommandLine.findCommandLinePrograms(packages), index);
    }

    /**
     * Writes an index: a line with the packages that were scanned, then one line per program, simple name and
     * class name separated by a tab, sorted by simple name.
     */
    static void write(final List<String> packages, final Map<String, Class<?>> programs, final Path index) throws IOException {
        final List<String> lines = new ArrayList<>();
        lines.add(PACKAGES_KEY + "\t" + String.join(",", packages));
        new TreeMap<>(programs).forEach((simpleName, clazz) -> lines.add(simpleName + "\t" + clazz.getName()));
        Files.write(index, lines, StandardCharsets.UTF_8);
    }

    /**
     * @return the programs in the index on the classpath, simple name to class name, or {@code null} if there is no
     * index or it was written for packages other than {@code packages}
     */
    static Map<String, String> read(final List<String> packages) {
        try (final InputStream in = PicardCommandLine.class.getResourceAsStream(RESOURCE_NAME)) {
            return in == null ? null : read(packages, in);
        } catch (final IOException e) {
            throw new UncheckedIOException(e);
        }
    }

    static Map<String, String> read(final List<String> packages, final InputStream in) throws IOException {
        final BufferedReader reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8));
        final String header = reader.readLine();
        if (header == null || !header.equals(PACKAGES_KEY + "\t" + String.join(",", packages))) {
            return null;
        }
        final Map<String, String> programs = new HashMap<>();
        String line;
        while ((line = reader.readLine()) != null) {
            final int tab = line.indexOf('\t');
            programs.put(line.substring(0, tab), line.substring(tab + 1));
        }
        return programs;
    }

    /**
     * @param programs an index, as returned by {@link #read(List)}; may be {@code null}
     * @return the class of the program named {@code simpleName} in {@code programs}, or {@code null} if there is no
     * index, it does not hold the name, or the class cannot be loaded
     */
    static Class<?> find(final Map<String, String> programs, final String simpleName) {
        final String className = programs == null ? null : programs.get(simpleName);
        if (className == null) {
            return null;
        }
        try {
            // the same loader the package scan uses
            return Class.forName(className, false, Thread.currentThread().getContextClassLoader());
        } catch (final ClassNotFoundException | LinkageError e) {
            return null;
        }
    }
}
