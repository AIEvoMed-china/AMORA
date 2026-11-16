"""Use a checkmark for successful actions while retaining Qt's other dialogs."""

from PyQt5.QtCore import Qt, QRectF
from PyQt5.QtGui import QColor, QPainter, QPainterPath, QPen, QPixmap
from PyQt5.QtWidgets import QMessageBox as QtMessageBox

from .translations import TRANSLATIONS


_SUCCESS_TITLES = {
    translations[key]
    for translations in TRANSLATIONS.values()
    for key in ('dialog_success', 'dialog_save_successful', 'msg_save_successful', 'msg_config_imported')
    if key in translations
}


def success_icon_pixmap():
    pixmap = QPixmap(96, 96)
    pixmap.setDevicePixelRatio(2)
    pixmap.fill(Qt.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.Antialiasing)
    painter.setPen(Qt.NoPen)
    painter.setBrush(QColor('#27ae60'))
    painter.drawEllipse(QRectF(2, 2, 44, 44))
    painter.setPen(QPen(Qt.white, 4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
    check = QPainterPath()
    check.moveTo(13, 24)
    check.lineTo(21, 32)
    check.lineTo(35, 17)
    painter.drawPath(check)
    painter.end()
    return pixmap


class QMessageBox(QtMessageBox):
    @staticmethod
    def success(parent, title, text, buttons=QtMessageBox.Ok, defaultButton=QtMessageBox.NoButton):
        dialog = QtMessageBox(parent)
        dialog.setWindowTitle(title)
        dialog.setText(text)
        dialog.setIconPixmap(success_icon_pixmap())
        dialog.setStandardButtons(buttons)
        if defaultButton != QtMessageBox.NoButton:
            dialog.setDefaultButton(defaultButton)
        return dialog.exec_()

    @staticmethod
    def information(parent, title, text, buttons=QtMessageBox.Ok, defaultButton=QtMessageBox.NoButton):
        if title in _SUCCESS_TITLES:
            return QMessageBox.success(parent, title, text, buttons, defaultButton)
        return QtMessageBox.information(parent, title, text, buttons, defaultButton)
