package gridss;

import au.edu.wehi.idsv.sam.SamTags;
import org.junit.Test;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class AnnotateVariantsAutoCramDecodeTest {
	@Test
	public void decodes_the_standard_and_gridss_tags() {
		for (String tag : new String[] { "SA", "NM", "MC", "MQ", "RG", "R2", "Q2", SamTags.IS_ASSEMBLY, SamTags.ASSEMBLY_EVIDENCE_EVIDENCEID }) {
			assertTrue(tag, AnnotateVariants.READ_TAGS_TO_DECODE.contains(tag));
		}
	}
	@Test
	public void skips_user_defined_tags() {
		for (String tag : new String[] { "tp", "t0", "X1", "XB", "si", "rq", "MD", "AS" }) {
			assertFalse(tag, AnnotateVariants.READ_TAGS_TO_DECODE.contains(tag));
		}
	}
}
