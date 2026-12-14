from qgis.core import QgsProcessingProvider
from qgis.PyQt.QtGui import QIcon
import os
from .logwin_filter_algorithm import (
    LogWinVectorFilterAlgorithm,
    LogWinCsvFilterAlgorithm,
    LogWinRinexFilterAlgorithm,
)
from .basar_lambda_engine import LambdaBasarBenchmarkAlgorithm
from .sp3_ppp_algorithm import Sp3IfPppAlgorithm


class BkalSkalGnssProvider(QgsProcessingProvider):
    def id(self):
        return "bkal_skal_gnss"

    def name(self):
        return "B_kal + S_kal GNSS"

    def longName(self):
        return self.name()

    def icon(self):
        icon_path = os.path.join(os.path.dirname(__file__), "icon.svg")
        return QIcon(icon_path)

    def loadAlgorithms(self):
        self.addAlgorithm(LogWinVectorFilterAlgorithm())
        self.addAlgorithm(LogWinCsvFilterAlgorithm())
        self.addAlgorithm(LogWinRinexFilterAlgorithm())
        self.addAlgorithm(LambdaBasarBenchmarkAlgorithm())
        self.addAlgorithm(Sp3IfPppAlgorithm())
