from .provider import BkalSkalGnssProvider
from qgis.core import QgsApplication, QgsMessageLog, Qgis
from qgis.PyQt.QtWidgets import QAction
from qgis.PyQt.QtGui import QIcon
import os


class BkalSkalGnssPlugin:
    def __init__(self, iface):
        self.iface = iface
        self.provider = None
        self.action = None

    def initProcessing(self):
        self.provider = BkalSkalGnssProvider()
        QgsApplication.processingRegistry().addProvider(self.provider)

    def initGui(self):
        self.initProcessing()
        icon_path = os.path.join(os.path.dirname(__file__), "icon.svg")
        self.action = QAction(QIcon(icon_path), "B_kal + S_kal LogWin Filter", self.iface.mainWindow())
        self.action.setToolTip("Open B_kal + S_kal LogWin GNSS filter")
        self.action.triggered.connect(self.run_dialog)
        self.iface.addToolBarIcon(self.action)
        self.iface.addPluginToMenu("&GNSS / Geomatics", self.action)

    def unload(self):
        if self.provider is not None:
            QgsApplication.processingRegistry().removeProvider(self.provider)
            self.provider = None
        if self.action is not None:
            self.iface.removeToolBarIcon(self.action)
            self.iface.removePluginMenu("&GNSS / Geomatics", self.action)
            self.action = None

    def run_dialog(self):
        try:
            import processing
            processing.execAlgorithmDialog("bkal_skal_gnss:logwin_vector_filter", {})
        except Exception as exc:
            QgsMessageLog.logMessage(
                f"Could not open LogWin dialog: {exc}",
                "B_kal + S_kal GNSS",
                Qgis.Warning,
            )


def classFactory(iface):
    return BkalSkalGnssPlugin(iface)
