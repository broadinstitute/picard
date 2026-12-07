package picard.util;

import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.Locale;

public class BaitDesignerTest {

    @Test
    public void testBaitNamesDoNotDependOnDefaultLocale() {
        final Locale defaultLocale = Locale.getDefault();
        try {
            for (final Locale locale : new Locale[]{Locale.US, Locale.GERMANY, Locale.FRANCE}) {
                Locale.setDefault(locale);
                Assert.assertEquals(new BaitDesigner().makeBaitName("target", 1234, 2000), "target_bait#1,234", locale.toString());
            }
        } finally {
            Locale.setDefault(defaultLocale);
        }
    }
}
