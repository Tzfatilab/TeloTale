"""Guard complete explicit check coverage and fail-closed tool requirements."""
import unittest
from unittest.mock import patch
from tests import quality_gates as gates


class QualityGateChecks(unittest.TestCase):
    def test_every_check_module_is_classified(self):
        gates.validate_inventory()

    def test_missing_external_tool_is_a_failure(self):
        with patch.object(gates.shutil, 'which', return_value=None):
            with self.assertRaisesRegex(RuntimeError, 'samtools'):
                gates.require_tools('samtools')

    def test_qt_and_scientific_groups_do_not_enter_headless_runner(self):
        self.assertFalse(set(gates.HEADLESS) & set(gates.QT + gates.SCIENTIFIC))
        self.assertFalse(set(gates.FAST) & set(gates.HEADLESS))

    def test_nested_qt_suites_expand_into_individual_cases(self):
        class Example(unittest.TestCase):
            def test_one(self):
                pass
        suite = unittest.TestSuite([unittest.defaultTestLoader.loadTestsFromTestCase(Example)])
        self.assertEqual(len(list(gates.test_ids(suite))), 1)

    def test_missing_inventory_member_is_a_failure(self):
        with patch.object(gates, 'HEADLESS', gates.HEADLESS + ('check_missing_fixture',)):
            with self.assertRaisesRegex(RuntimeError, 'missing checks.*check_missing_fixture'):
                gates.validate_inventory()

    def test_empty_unit_module_is_a_failure(self):
        with patch.object(gates.unittest.defaultTestLoader, 'loadTestsFromName', return_value=unittest.TestSuite()):
            with self.assertRaisesRegex(RuntimeError, 'No unittest cases'):
                gates.unit_checks(('empty_module',))
