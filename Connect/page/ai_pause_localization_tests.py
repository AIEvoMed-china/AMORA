import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PyQt5.QtWidgets import QApplication, QPushButton

from Connect.page.MainWindow import GeneDiseaseApp


class AiPauseLocalizationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        cls.window = GeneDiseaseApp()
        cls.window.show()
        cls.app.processEvents()

    @classmethod
    def tearDownClass(cls):
        cls.window.hide()

    def _shown_pause_controls(self):
        return [
            button
            for button in self.window.findChildren(QPushButton)
            if (
                button.objectName() == 'aiPauseButton'
                or button.property('aiControlRole') == 'pause'
            )
            and not button.isHidden()
        ]

    def test_duplicate_pause_control_is_hidden_and_only_canonical_control_remains(self):
        duplicate = type(self.window.ai_pause_btn)('暂停', self.window.ai_conversation_main)
        duplicate.setObjectName('aiPauseButton')
        duplicate.setProperty('aiControlRole', 'pause')
        duplicate.show()
        self.app.processEvents()

        self.window._refresh_ai_action_buttons()
        self.app.processEvents()

        self.assertTrue(duplicate.isHidden())
        self.assertEqual(self._shown_pause_controls(), [self.window.ai_pause_btn])

    def test_pause_text_follows_ui_language_without_bilingual_duplicates(self):
        self.window.language_combo.setCurrentIndex(0)
        self.app.processEvents()
        self.window._refresh_ai_action_buttons()
        self.assertEqual(self.window.ai_pause_btn.text(), 'Pause')
        self.assertEqual(len(self._shown_pause_controls()), 1)

        self.window.language_combo.setCurrentIndex(1)
        self.app.processEvents()
        self.window._refresh_ai_action_buttons()
        self.assertEqual(self.window.ai_pause_btn.text(), '暂停')
        self.assertEqual(len(self._shown_pause_controls()), 1)


if __name__ == '__main__':
    unittest.main()
