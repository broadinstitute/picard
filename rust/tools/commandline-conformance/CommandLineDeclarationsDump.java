import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.LegacyCommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.NamedArgumentDefinition;

/**
 * The names each of Picard's two parsers accepts, per tool.
 *
 * A `NAME=value` command line is parsed by `LegacyCommandLineArgumentParser`, which looks every
 * name up, upper-cased, in its private `optionMap`. A key of that map is a name the parser
 * accepts and nothing else is, so the map is dumped rather than the documentation: the hidden
 * `DROP_MISSING_CONTIGS` of `BedToIntervalList` is in it and in no inventory, and
 * `MarkDuplicatesWithMateCigar` has no `TAGGING_POLICY` although `MarkDuplicates` does.
 *
 * A command line with a `-` word is parsed by Barclay's own parser, which declares a different
 * set: `help`, `version` and `arguments_file`, and the flow arguments of a collection the legacy
 * parser never sees. Its full and short names are the `barclay` rows.
 *
 * What the legacy parser checks of a value before the tool runs is the `option` rows: whether the
 * option is a collection (a single value set twice is refused), whether it is optional (`null`
 * for a required one is refused), and the type `constructFromString` builds the value with (an
 * enum takes one of its constants, a number refuses what its `String` constructor refuses).
 *
 * What Barclay's parser checks once every word is read is the `validate` rows, one per
 * definition that is required or names a mutex partner, in `getNamedArgumentDefinitions` order,
 * which is the order `validateArguments` reports the first failure in: an argument given with a
 * mutex partner, or a required one not given (a collection: left empty) with none of its partners
 * given. The partners are the annotation's own list, in its order, because the message prints it.
 *
 * Rows: `legacy <tool> <key> <long name>`, `barclay <tool> <name>`,
 * `option <tool> <long name> <collection> <optional> <type> <enum constants>`,
 * `validate <tool> <full name> <collection> <optional> <starts empty> <mutex,...>`, and
 * `positional <tool> <min> <max>` for a tool that takes positional words.
 */
public class CommandLineDeclarationsDump {
    public static void main(final String[] args) throws Exception {
        System.out.println("# CommandLineDeclarationsDump: the names Picard's two parsers accept, per tool");
        for (final Map.Entry<String, Class<?>> entry : Declarations.tools().entrySet()) {
            final String tool = entry.getKey();
            final List<NamedArgumentDefinition> named = Declarations.barclay(entry.getValue()).getNamedArgumentDefinitions();
            final LegacyCommandLineArgumentParser parser = Declarations.legacy(entry.getValue());
            final Map<String, Object> map = (Map<String, Object>) Declarations.read(parser, "optionMap");
            for (final Map.Entry<String, Object> option : new TreeMap<>(map).entrySet()) {
                System.out.println("legacy\t" + tool + "\t" + option.getKey() + "\t" + Declarations.read(option.getValue(), "name"));
            }
            final java.lang.reflect.Method underlying =
                LegacyCommandLineArgumentParser.class.getDeclaredMethod("getUnderlyingType", java.lang.reflect.Field.class);
            underlying.setAccessible(true);
            final Map<String, Object> byName = new TreeMap<>();
            for (final Object definition : map.values()) byName.put((String) Declarations.read(definition, "name"), definition);
            for (final Map.Entry<String, Object> option : byName.entrySet()) {
                final Object definition = option.getValue();
                final Class<?> type = (Class<?>) underlying.invoke(parser, Declarations.read(definition, "field"));
                final StringBuilder constants = new StringBuilder();
                if (type.isEnum()) {
                    for (final Object c : type.getEnumConstants()) {
                        if (constants.length() > 0) constants.append(',');
                        constants.append(((Enum<?>) c).name());
                    }
                }
                System.out.println("option\t" + tool + "\t" + option.getKey() + "\t" + Declarations.read(definition, "isCollection")
                    + "\t" + Declarations.read(definition, "optional") + "\t" + type.getName() + "\t" + constants);
            }
            for (final NamedArgumentDefinition definition : named) {
                System.out.println("barclay\t" + tool + "\t" + definition.getFullName());
                if (!definition.getShortName().isEmpty()) {
                    System.out.println("barclay\t" + tool + "\t" + definition.getShortName());
                }
            }
            for (final NamedArgumentDefinition definition : named) {
                final Argument annotation = definition.getUnderlyingField().getAnnotation(Argument.class);
                final String[] mutex = annotation == null ? new String[0] : annotation.mutex();
                if (definition.isControlledByPlugin() || (definition.isOptional() && mutex.length == 0)) continue;
                final Object value = definition.getArgumentValue();
                // validateArguments counts a scalar missing only while its value is null, so a default satisfies it.
                final boolean empty = definition.isCollection()
                    ? value == null || ((java.util.Collection<?>) value).isEmpty()
                    : value == null;
                System.out.println("validate\t" + tool + "\t" + definition.getLongName() + "\t" + definition.isCollection()
                    + "\t" + definition.isOptional() + "\t" + empty + "\t" + String.join(",", mutex));
            }
            if (Declarations.takesPositional(parser)) {
                System.out.println("positional\t" + tool + "\t" + Declarations.read(parser, "minPositionalArguments")
                    + "\t" + Declarations.read(parser, "maxPositionalArguments"));
            }
        }
    }
}
